# Allocation of the cells to draw from each file: synthetic tables only.

sampling_tab <- function() {
  data.frame(
    batch = rep(c("B01", "B02", "B03"), times = c(10, 10, 20)),
    condition = c(rep(c("C01", "C02"), each = 5),
                  rep("C01", 8), rep("C02", 2),
                  rep("C01", 8), rep("C02", 12)),
    TOT = rep(c(1000, 6000, 2000), times = c(10, 10, 20)),
    stringsAsFactors = FALSE
  )
}

test_that("the split is equal at each level by default", {
  res <- fb_alloc_files(sampling_tab(), N = 12000, seed = 1)
  totals <- attr(res, "cell_totals")
  expect_equal(unname(as.vector(totals)), rep(2000, 6))
  expect_equal(sum(res$n_pick), 12000)
  expect_type(res$n_pick, "integer")
  expect_true(all(res$n_pick <= res$TOT))
  expect_false(any(res$capacity_reached))
  expect_equal(nrow(res), nrow(sampling_tab()))
})

test_that("condition weights split each batch", {
  res <- fb_alloc_files(sampling_tab(), N = 12000, cond_w = c(C01 = 1, C02 = 2),
                        seed = 1)
  totals <- attr(res, "cell_totals")
  expect_equal(unname(totals[, "C01"]), rep(1333, 3))
  expect_equal(unname(totals[, "C02"]), rep(2667, 3))
  expect_equal(unname(rowSums(totals)), rep(4000, 3))
})

test_that("batch weights split the total", {
  res <- fb_alloc_files(sampling_tab(), N = 12000, cond_col = NULL,
                        batch_w = c(B01 = 1, B02 = 1, B03 = 2), seed = 1)
  by_batch <- tapply(res$n_pick, res$batch, sum)
  expect_equal(as.vector(by_batch), c(3000, 3000, 6000))
})

test_that("file weights split a cell", {
  tab <- sampling_tab()
  tab$w <- 1
  tab$w[tab$batch == "B03" & tab$condition == "C02"][1:3] <- 2
  res <- fb_alloc_files(tab, N = 12000, w_col = "w", seed = 1)
  cell <- res[res$batch == "B03" & res$condition == "C02", ]
  expect_equal(cell$n_ideal[1:3], rep(266.67, 3))
  expect_equal(cell$n_ideal[4:12], rep(133.33, 9))
  expect_equal(sum(cell$n_pick), 2000)
  expect_true(all(cell$n_pick[1:3] >= 266))
})

test_that("a file short of cells gives its share to the others of its cell", {
  tab <- data.frame(TOT = c(10, 1000, 1000))
  res <- fb_alloc_files(tab, N = 300, batch_col = NULL, cond_col = NULL,
                        seed = 1)
  expect_equal(res$n_pick, c(10L, 145L, 145L))
  expect_equal(res$capacity_reached, c(TRUE, FALSE, FALSE))
  expect_equal(res$n_ideal, rep(100, 3))
  # the redistribution follows the weights
  tab$w <- c(1, 1, 3)
  res <- fb_alloc_files(tab, N = 300, batch_col = NULL, cond_col = NULL,
                        w_col = "w", seed = 1)
  # 300 * (1, 1, 3) / 5 = (60, 60, 180); the 50 missing cells of file 1 go
  # to files 2 and 3 in the ratio 1:3, so (72.5, 217.5) before rounding
  expect_equal(res$n_pick[1], 10L)
  expect_equal(sum(res$n_pick), 300)
  expect_true(all(res$n_pick[2:3] %in% c(72L, 73L, 217L, 218L)))
})

test_that("a file with weight 0 is never used", {
  tab <- data.frame(TOT = c(1000, 1000, 1000), w = c(0, 1, 1))
  res <- fb_alloc_files(tab, N = 100, batch_col = NULL, cond_col = NULL,
                        w_col = "w", seed = 1)
  expect_equal(res$n_pick, c(0L, 50L, 50L))
  # even when the others cannot supply the cells
  expect_error(
    fb_alloc_files(tab, N = 2500, batch_col = NULL, cond_col = NULL,
                   w_col = "w"),
    "too large")
})

test_that("a cell that cannot give its share stops, with the largest N", {
  tab <- data.frame(
    batch = rep(c("A", "B"), c(2, 2)), TOT = c(50, 50, 500, 500)
  )
  expect_error(
    fb_alloc_files(tab, N = 1000, cond_col = NULL),
    "largest N this design can give is about 200 \\(limited by A")
  res <- fb_alloc_files(tab, N = 200, cond_col = NULL, seed = 1)
  expect_equal(as.vector(tapply(res$n_pick, res$batch, sum)), c(100, 100))
  # the shortfall is not moved to the other batch
  expect_error(fb_alloc_files(tab, N = 202, cond_col = NULL), "too large")
})

test_that("incomplete designs", {
  tab <- sampling_tab()
  tab <- tab[!(tab$batch == "B02" & tab$condition == "C01"), ]
  expect_warning(fb_alloc_files(tab, N = 6000, seed = 1), "B02 / C01")
  expect_error(fb_alloc_files(tab, N = 6000, incomplete = "stop"),
               "Incomplete design")
  expect_message(
    res <- fb_alloc_files(tab, N = 6000, incomplete = "common", seed = 1),
    "Keeping only conditions")
  expect_true(all(res$n_pick[res$condition == "C01"] == 0))
  expect_true(all(is.na(res$capacity_reached[res$condition == "C01"])))
  expect_true(all(is.na(res$n_ideal[res$condition == "C01"])))
  expect_equal(unname(attr(res, "cell_totals")[, "C02"]), rep(2000, 3))
  only <- data.frame(batch = c("a", "b"), condition = c("x", "y"), TOT = 100)
  expect_error(fb_alloc_files(only, N = 10, incomplete = "common"),
               "No condition is present in every batch")
})

test_that("levels can be turned off, and their weights are then ignored", {
  tab <- data.frame(TOT = rep(1000, 4))
  res <- fb_alloc_files(tab, N = 100, batch_col = NULL, cond_col = NULL)
  expect_equal(res$n_pick, rep(25L, 4))
  expect_message(
    fb_alloc_files(tab, N = 100, batch_col = NULL, cond_col = NULL,
                   batch_w = c(a = 1)),
    "batch_w ignored")
  expect_message(
    fb_alloc_files(tab, N = 100, batch_col = NULL, cond_col = NULL,
                   cond_w = c(a = 1)),
    "cond_w ignored")
})

test_that("the seed only breaks the rounding ties", {
  tab <- data.frame(TOT = rep(1000, 3))
  plan <- function(seed) {
    fb_alloc_files(tab, N = 100, batch_col = NULL, cond_col = NULL,
                   seed = seed)$n_pick
  }
  expect_equal(plan(7), plan(7))
  expect_equal(sum(plan(7)), 100)
  expect_gt(length(unique(lapply(1:30, plan))), 1)
})

test_that("wrong inputs are refused", {
  tab <- sampling_tab()
  expect_error(fb_alloc_files(tab, N = 0), "Must be >= 1")
  expect_error(fb_alloc_files(tab, N = 10.5), "count")
  expect_error(fb_alloc_files(tab, N = 10, n_col = "nope"),
               "Column\\(s\\) not found: nope")
  bad <- tab
  bad$batch[2] <- NA
  expect_error(fb_alloc_files(bad, N = 10), "Missing values")
  bad <- tab
  bad$TOT[1] <- 10.5
  expect_error(fb_alloc_files(bad, N = 10), "whole numbers")
  bad$TOT[1] <- -1
  expect_error(fb_alloc_files(bad, N = 10), "whole numbers")
  expect_error(fb_alloc_files(tab, N = 10, cond_w = c(C01 = 1)),
               "Condition weights missing for: C02")
  expect_error(fb_alloc_files(tab, N = 10, cond_w = c(1, 2)), "named vector")
  expect_error(fb_alloc_files(tab, N = 10, cond_w = c(C01 = 1, C02 = -1)),
               ">= 0")
  tab$w <- -1
  expect_error(fb_alloc_files(tab, N = 10, w_col = "w"), "File weights")
})

test_that("with a flowBunch, the pheno table gets the counts", {
  fb <- flowBunch()
  fb@pheno <- sampling_tab()
  rownames(fb@pheno) <- paste0("f", seq_len(nrow(fb@pheno)))
  out <- fb_alloc_files(fb, N = 12000, suffix = "run1", seed = 3)
  expect_s4_class(out, "flowBunch")
  expect_equal(rownames(out@pheno), rownames(fb@pheno))
  expect_equal(out@pheno[colnames(fb@pheno)], fb@pheno)
  # only the counts by default
  expect_equal(
    setdiff(colnames(out@pheno), colnames(fb@pheno)), "sampling_counts_run1")
  expect_equal(sum(out@pheno$sampling_counts_run1), 12000)
  # the same plan as for the table
  tab <- fb_alloc_files(sampling_tab(), N = 12000, seed = 3)
  expect_equal(out@pheno$sampling_counts_run1, tab$n_pick)
  # with the details
  full <- fb_alloc_files(fb, N = 12000, suffix = "run1", seed = 3, details = TRUE)
  expect_equal(
    setdiff(colnames(full@pheno), colnames(fb@pheno)),
    c("sampling_counts_run1", "sampling_ideal_run1", "sampling_full_run1"))
  expect_equal(full@pheno$sampling_ideal_run1, tab$n_ideal)
  expect_equal(full@pheno$sampling_full_run1, tab$capacity_reached)
  expect_match(tail(out@histo, 1)[[1]], "Sampling counts 'run1': N = 12000")
  expect_match(tail(out@histo, 1)[[1]], "seed 3")
  # a second design in another column
  twice <- fb_alloc_files(out, N = 6000, suffix = "run2")
  expect_true("sampling_counts_run2" %in% colnames(twice@pheno))
  expect_false("sampling_ideal_run2" %in% colnames(twice@pheno))
  expect_equal(out@pheno$sampling_counts_run1, twice@pheno$sampling_counts_run1)
})

test_that("a flowBunch needs a free, valid suffix", {
  fb <- flowBunch()
  fb@pheno <- sampling_tab()
  expect_error(fb_alloc_files(fb, N = 100), "suffix")
  expect_error(fb_alloc_files(fb, N = 100, suffix = "a b"), "suffix")
  out <- fb_alloc_files(fb, N = 100, suffix = "a")
  expect_error(fb_alloc_files(out, N = 100, suffix = "a"), "already has")
})
