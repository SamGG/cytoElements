# Figures of a clustering (R/fb_cluster_plots.R): markers and values, colour
# scales and limits, medians, sizes, heatmap and map. Synthetic cells only.

plots_fb <- function(n = 300) {
  fb <- flowBunch()
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "Nd142", "Nd143", "Nd144", "Time"),
    antigen = c("FSC-A", "CD3", "CD4", "", "Time"),
    transf_method = c(NA, "asinh", "asinh", "asinh", NA),
    transf_params = c(NA, 5, 5, 5, NA),
    c_min = c(NA, 0, NA, NA, NA), c_max = c(NA, 4, NA, NA, NA),
    stringsAsFactors = FALSE
  )
  set.seed(2)
  cl <- rep(c(1L, 2L, 3L), length.out = n)
  cl[1:6] <- 0L
  fb@exprs <- data.frame(
    "FSC-A" = runif(n, 0, 1000), Nd142 = cl * 50 + runif(n, 0, 10),
    Nd143 = runif(n, 0, 200), Nd144 = runif(n, 0, 100), Time = seq_len(n),
    file_no = 1L, cell_no = seq_len(n), U1 = rnorm(n) + cl, U2 = rnorm(n),
    check.names = FALSE
  )
  fb@options$transformed <- FALSE
  fb <- fb_add_reduction(fb, as.matrix(fb@exprs[c("U1", "U2")]), "UMAP")
  fb@exprs$U1 <- NULL
  fb@exprs$U2 <- NULL
  fb <- fb_add_clustering(fb, cl, "Leiden", labels = c("1" = "T cells"),
                          markers = c("Nd142", "Nd143"))
  fb_add_clustering(fb, cl, "Imported")
}

test_that("markers, their values and their names", {
  fb <- plots_fb()
  expect_identical(fb_default_markers(fb), c("Nd142", "Nd143", "Nd144"))
  x <- fb_marker_values(fb, c("Nd142", "Nd143"))
  expect_identical(colnames(x), c("Nd142", "Nd143"))
  expect_equal(x[, "Nd142"], asinh(fb@exprs$Nd142 / 5))
  expect_identical(dim(fb_marker_values(fb, rows = 1:10)), c(10L, 3L))
  fb_t <- fb
  fb_t@options$transformed <- TRUE
  expect_equal(fb_marker_values(fb_t, "Nd143")[, 1], fb@exprs$Nd143)
  expect_error(fb_marker_values(fb, "nope"), "not in the cells")
  expect_identical(fb_marker_labels(fb, c("Nd142", "Nd144", "Nd142")),
                   c("CD3", "Nd144", "CD3_1"))
  # the markers of a clustering: recorded, else the panel
  expect_identical(.clustering_markers(fb, "Leiden"), c("Nd142", "Nd143"))
  expect_identical(.clustering_markers(fb, "Imported"),
                   c("Nd142", "Nd143", "Nd144"))
})

test_that("colour scales and limits", {
  expect_identical(fb_palette("Viridis", 5), grDevices::hcl.colors(5, "Viridis"))
  expect_identical(fb_palette("Grays", 5),
                   grDevices::hcl.colors(5, "Grays", rev = TRUE))
  expect_warning(p <- fb_palette("nope", 3), "not known")
  expect_identical(p, grDevices::hcl.colors(3, "Viridis"))

  fb <- plots_fb()
  x <- fb_marker_values(fb, c("Nd142", "Nd143"))
  q <- fb_color_limits(fb, x, "1-99%")
  expect_equal(unname(q[, "Nd143"]),
               unname(stats::quantile(x[, "Nd143"], c(0.01, 0.99))))
  cv <- fb_color_limits(fb, x, "c_values")
  expect_identical(unname(cv[, "Nd142"]), c(0, 4))          # from the panel
  expect_identical(cv[, "Nd143"], q[, "Nd143"])             # not given: 1-99 %
  expect_match(attr(cv, "description"), "1 of 2 markers")
  med <- rbind(c(1, 2), c(3, 5))
  mm <- fb_color_limits(fb, x, "min-max", medians = med)
  expect_identical(unname(mm[, 1:2]), cbind(c(1, 3), c(2, 5)))
  expect_error(fb_color_limits(fb, x, "min-max"), "needs the medians")
})

test_that("medians and colours of the clusters", {
  fb <- plots_fb()
  m <- fb_cluster_medians(fb, "Leiden")
  expect_identical(m$code, 1:3)
  expect_identical(m$label, c("T cells", "2", "3"))
  expect_identical(sum(m$cells), 294L)
  expect_equal(sum(m$percent), 100 * 294 / 300)
  expect_identical(names(m)[-(1:4)], c("CD3", "CD4"))
  expect_identical(attr(m, "channels"), c("Nd142", "Nd143"))
  cl <- fb@exprs$Leiden
  expect_equal(m$CD3[2],
               stats::median(asinh(fb@exprs$Nd142[cl == 2] / 5)))
  expect_null(fb_cluster_colours(fb, "Leiden"))
  col <- fb_cluster_colours(fb, "Leiden", fallback = TRUE)
  expect_identical(names(col), c("0", "1", "2", "3"))
  expect_identical(col[["0"]], "#969696")
  expect_true(all(grepl("^#[0-9A-F]{6}$", col)))
  expect_error(fb_cluster_medians(fb, "UMAP"), "No clustering")
})

test_that("sizes, heatmap and map draw into PNG files", {
  fb <- plots_fb()
  d <- new_dir()
  f <- file.path(d, "sizes.png")
  tab <- fb_plot_cluster_sizes(fb, "Leiden", file = f)
  expect_true(file.exists(f))
  expect_identical(tab$label, c("1 T cells", "2", "3", "unassigned"))
  expect_equal(sum(tab$percent), 100)
  tab2 <- fb_plot_cluster_sizes(fb, "Leiden", colours = NA,
                                file = file.path(d, "grey.png"))
  expect_identical(nrow(tab2), 4L)

  f <- file.path(d, "map.png")
  centers <- fb_plot_cluster_map(fb, "Leiden", "UMAP", max_cells = 100,
                                 file = f)
  expect_true(file.exists(f))
  expect_identical(centers$code, 1:3)
  expect_error(fb_plot_cluster_map(fb, "Leiden", "nope"), "No dimension")

  skip_if_not_installed("pheatmap")
  f <- file.path(d, "heat.png")
  h <- fb_plot_cluster_heatmap(fb, "Leiden", scaling = "min-max",
                               palette = "Mako", highlight = "Nd142", file = f)
  expect_true(file.exists(f))
  expect_setequal(h$row_order, 1:3)
  expect_identical(colnames(h$limits), c("Nd142", "Nd143"))
  expect_match(h$description, "median of the clusters")
  # the rows of another heatmap, the markers in the order of the workspace
  h2 <- fb_plot_cluster_heatmap(fb, "Leiden", markers = "Nd144",
                                row_order = rev(h$row_order),
                                markers_order = c("CD4", "CD3"),
                                file = file.path(d, "other.png"))
  expect_identical(h2$row_order, rev(h$row_order))
  expect_identical(names(h2$medians)[5], "Nd144")
})
