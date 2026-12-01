# The bi-channel view: margins, groups of files, transformed cells, the plot.
# Synthetic objects only.

# a flowBunch with loaded cells: three files of 300 cells, two marker channels
fb_loaded_cells <- function() {
  set.seed(7)
  fb <- flowBunch()
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "CD3", "CD4"), antigen = c("FSC-A", "CD3", "CD4"),
    stringsAsFactors = FALSE
  )
  fb <- suppressMessages(fb_tr_set_params(fb, "asinh", 100))
  fb <- fb_tr_set_table(fb, data.frame(channel = "CD4", method = "asinh",
                                       params = 50, offset = 20))
  fb@pheno <- data.frame(
    file_no = 1:3, sample_id = c("a", "b", "c"), batch = c("b1", "b1", "b2"),
    condition = c("ctrl", "treated", "ctrl"), stringsAsFactors = FALSE
  )
  n <- 300
  fb@exprs <- data.frame(
    `FSC-A` = runif(3 * n, 0, 1e5), CD3 = rnorm(3 * n, 500, 600),
    CD4 = rnorm(3 * n, 100, 300), file_no = rep(1:3, each = n),
    cell_no = rep(seq_len(n), 3), check.names = FALSE
  )
  fb
}

# the plot is drawn to a null device
draw <- function(p) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  suppressWarnings(print(p))
  invisible(TRUE)
}

test_that("margins: nop, clip and stack", {
  z <- c(-2, 0, 1, 5, 8, 10, NA)
  expect_equal(process_margin_values(z, 0, 8, "nop"), z)
  clipped <- process_margin_values(z, 0, 8, "clip")                 # strictly inside
  expect_equal(clipped, c(NA, NA, 1, 5, NA, NA, NA))
  stacked <- process_margin_values(z, 0, 8, "stack")
  expect_equal(stacked, c(0, 0, 1, 5, 8, 8, NA))
  expect_error(process_margin_values(z, 0, 8, "other"))               # the message depends on the locale
  expect_error(process_margin_values(z, 8, 0), "z_min must be below z_max")
  expect_error(process_margin_values(z, 0, 8, neg_rand = 0.3), "<= 0")
  expect_equal(process_margin_values(z), z)                           # the default is nop
})

test_that("the lowest intensities are spread in a band under the lower limit", {
  z <- c(-5, 0, 0, 0.0, 3, 9)
  out <- process_margin_values(z, 0, 8, neg_rand = -0.3, seed = 1)
  low <- z <= 0
  expect_true(all(out[low] >= -0.3 & out[low] <= 0))
  expect_equal(out[!low], z[!low])                                    # the others are left as they are
  expect_equal(length(unique(out[low])), sum(low))                    # spread, not all equal
  # clip then keeps what is above the lowered limit
  clipped <- process_margin_values(z, 0, 8, "clip", neg_rand = -0.3, seed = 1)
  expect_equal(is.na(clipped), c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
  # with bins, the band goes up to the first break above the lower limit
  w <- c(0, 0.2, 0.5, 4)
  binned <- process_margin_values(w, 0.5, 6, neg_rand = -1, z_bins = 6, seed = 2)
  breaks <- seq(-0.5, 6, length.out = 7)
  top <- breaks[which.max(breaks >= 0.5)]
  expect_true(all(binned[1:3] >= -0.5 & binned[1:3] <= top))
  expect_equal(binned[4], 4)
})

test_that("a seed makes the spread reproducible and leaves the random numbers alone", {
  z <- rep(-1, 20)
  expect_equal(process_margin_values(z, 0, 8, neg_rand = -1, seed = 4),
               process_margin_values(z, 0, 8, neg_rand = -1, seed = 4))
  set.seed(1)
  expected <- runif(1)
  set.seed(1)
  process_margin_values(z, 0, 8, neg_rand = -1, seed = 99)
  expect_equal(runif(1), expected)
})

test_that("the group of each file is built from one or two columns", {
  fb <- fb_loaded_cells()
  expect_equal(as.character(fb_filter_pheno(fb)$combo), rep("All", 3))
  one <- fb_filter_pheno(fb, "batch")
  expect_equal(as.character(one$combo), c("b1", "b1", "b2"))
  expect_s3_class(one$combo, "factor")
  both <- fb_filter_pheno(fb, "batch", "condition")
  expect_equal(as.character(both$combo), c("b1_ctrl", "b1_treated", "b2_ctrl"))
  inter <- fb_filter_pheno(fb, "batch", "condition", interaction = TRUE)
  expect_equal(levels(inter$combo), c("b1.ctrl", "b2.ctrl", "b1.treated"))
  expect_equal(as.character(fb_filter_pheno(fb, group2_col = "condition")$combo),
               c("ctrl", "treated", "ctrl"))
  expect_equal(fb_filter_pheno(fb@pheno, "batch")$combo, one$combo)  # a pheno table works too
  # numbers keep their order
  ph <- data.frame(file_no = 1:3, dose = c(10, 2, 100))
  expect_equal(levels(fb_filter_pheno(ph, "dose")$combo), c("2", "10", "100"))
})

test_that("files are filtered by the values of a column", {
  fb <- fb_loaded_cells()
  out <- fb_filter_pheno(fb, "batch", filter_col = "condition", filter_vals = "ctrl")
  expect_equal(out$file_no, c(1L, 3L))
  expect_equal(levels(out$combo), c("b1", "b2"))
  expect_equal(nrow(fb_filter_pheno(fb, "batch", filter_col = "condition")), 3)   # no values: all
  expect_equal(nrow(fb_filter_pheno(fb, "batch", filter_col = "condition",
                                    filter_vals = "none such")), 0)
  expect_error(fb_filter_pheno(fb, "nope"), "Not in the pheno table: nope")
  expect_error(fb_filter_pheno(fb, filter_col = "nope", filter_vals = "x"), "nope")
  expect_error(fb_filter_pheno(1), "flowBunch or a pheno")
})

test_that("cells come transformed as set in the panel, with a random value and their group", {
  fb <- fb_loaded_cells()
  ph <- fb_filter_pheno(fb, "batch")
  cells <- fb_bi_cells(fb, ph, "CD3", "CD4", seed = 3)
  expect_named(cells, c("CD3", "CD4", "rand", "combo", "file_no"))
  expect_equal(nrow(cells), 900)
  expect_equal(cells$CD3, asinh(fb@exprs$CD3 / 100))
  expect_equal(cells$CD4, asinh((fb@exprs$CD4 - 20) / 50))              # with its offset
  expect_true(all(cells$rand > -0.5 & cells$rand < 0.5))
  expect_equal(cells, fb_bi_cells(fb, ph, "CD3", "CD4", seed = 3))
  expect_equal(as.character(cells$combo[c(1, 900)]), c("b1", "b2"))
  # only the files of pheno
  ph2 <- fb_filter_pheno(fb, "batch", filter_col = "condition", filter_vals = "ctrl")
  sub <- fb_bi_cells(fb, ph2, "CD3", "CD4")
  expect_equal(sort(unique(sub$file_no)), c(1L, 3L))
  # a channel without transformation is not transformed
  fb@panel$transf_method[2] <- NA
  expect_equal(fb_bi_cells(fb, ph, "FSC-A", "CD3")$`FSC-A`, fb@exprs$`FSC-A`)
})

test_that("cells are refused when they cannot be used", {
  fb <- fb_loaded_cells()
  ph <- fb_filter_pheno(fb, "batch")
  expect_error(fb_bi_cells(fb, ph, "CD3", "CD3"), "must be different")
  expect_error(fb_bi_cells(fb, ph, "CD3", "nope"), "Not in the loaded cells: nope")
  expect_error(fb_bi_cells(fb, ph[, c("file_no", "sample_id")], "CD3", "CD4"), "combo")
  expect_error(fb_bi_cells(fb, ph[0, ], "CD3", "CD4"), "None of the loaded cells")
  done <- fb
  done@options$transformed <- TRUE
  expect_error(fb_bi_cells(done, ph, "CD3", "CD4"), "already transformed")
  none <- fb
  none@exprs <- NULL
  expect_error(fb_bi_cells(none, ph, "CD3", "CD4"), "No cells loaded")
})

test_that("the view is drawn, for each way to process the margins", {
  fb <- fb_loaded_cells()
  fb <- fb_tr_set_table(fb, data.frame(
    channel = c("CD3", "CD4"), method = "asinh", params = c(100, 50),
    x_min = c(-1, -1), x_max = c(4, 4), c_min = 0, c_max = 3))
  cells <- fb_bi_cells(fb, fb_filter_pheno(fb, "batch", "condition"), "CD3", "CD4", seed = 1)
  cells <- cells[, c("CD3", "CD4", "rand", "combo")]
  p <- fb_bi_plot(cells, fb@panel)
  expect_s3_class(p, "patchwork")
  expect_true(draw(p))
  for (mp in c("nop", "clip", "stack")) {
    expect_true(draw(fb_bi_plot(cells, fb@panel, margin_process = mp, neg_rand = NA)), info = mp)
  }
  expect_true(draw(fb_bi_plot(cells, fb@panel, margin_process = c("clip", "stack"), neg_rand = -0.2)))
  expect_warning(
    p2 <- fb_bi_plot(cells, fb@panel, margin_process = "cliplo_stackhi"), "neg_rand is ignored")
  expect_true(draw(p2))
  expect_no_warning(fb_bi_plot(cells, fb@panel, margin_process = "cliplo_stackhi", neg_rand = NA))
  expect_true(draw(fb_bi_plot(cells, fb@panel, color_by_x = TRUE)))
  expect_true(draw(fb_bi_plot(cells, fb@panel, x_bins = 50, y_bins = 30,
                              opt_dens_colormap = "plasma", opt_inty_colormap = "cividis")))
})

test_that("missing limits are the range of the cells, and many groups are drawn", {
  fb <- fb_loaded_cells()
  expect_false("x_min" %in% colnames(fb@panel))
  ph <- fb_filter_pheno(fb, "batch")
  cells <- fb_bi_cells(fb, ph, "CD3", "CD4")[, c("CD3", "CD4", "rand", "combo")]
  expect_true(draw(fb_bi_plot(cells, fb@panel, neg_rand = NA)))
  many <- cells
  many$combo <- factor(rep(sprintf("g%02d", 1:20), length.out = nrow(many)))
  expect_true(draw(fb_bi_plot(many, fb@panel, neg_rand = NA)))        # more than 15 lanes
})

test_that("the view refuses what it cannot draw", {
  fb <- fb_loaded_cells()
  cells <- fb_bi_cells(fb, fb_filter_pheno(fb, "batch"), "CD3", "CD4")
  expect_error(fb_bi_plot(cells[, c("CD3", "CD4", "file_no")], fb@panel), "rand and combo")
  expect_error(fb_bi_plot(cells[, c("CD3", "CD4", "rand", "combo")], fb@panel,
                          margin_process = c("nop", "clip", "stack")), "one for each axis")
  expect_error(fb_bi_plot(cells[, c("CD3", "CD4", "rand", "combo")], fb@panel,
                          margin_process = "other"))
  out <- fb_tr_set_table(fb, data.frame(channel = "CD3", method = "asinh", params = 100,
                                        x_min = 50, x_max = 60))
  expect_error(fb_bi_plot(cells[, c("CD3", "CD4", "rand", "combo")], out@panel,
                          margin_process = "clip", neg_rand = NA), "No cell left")
  expect_error(fb_bi_plot(setNames(cells[, c("CD3", "CD4", "rand", "combo")],
                                   c("nope", "CD4", "rand", "combo")), fb@panel),
               "Channel not in the panel: nope")
})
