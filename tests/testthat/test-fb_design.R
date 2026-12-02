# Design checks and table comparison: synthetic tables only.

design_pheno <- function(
    batch = c("b1", "b1", "b1", "b1", "b2", "b2", "b2", "b2"),
    condition = rep(c("ctrl", "ctrl", "treated", "treated"), 2),
    file_is_ref = c("1", NA, NA, NA, "1", NA, NA, NA),
    batch_is_ref = c("1", NA, NA, NA, NA, NA, NA, NA),
    TOT = rep(1000L, 8)
) {
  data.frame(
    file_name = paste0("f", seq_along(batch), ".fcs"),
    batch = batch, condition = condition, file_is_ref = file_is_ref,
    batch_is_ref = batch_is_ref, TOT = TOT, stringsAsFactors = FALSE
  )
}

checks <- function(res) res$issues$check[res$issues$level == "error"]
warns <- function(res) res$issues$check[res$issues$level == "warning"]

test_that("a complete, balanced design has no issue", {
  res <- fb_design_check(design_pheno(), require_ref_file = TRUE,
                         require_ref_batch = TRUE)
  expect_true(res$ok)
  expect_equal(nrow(res$issues), 0)
  expect_equal(unname(as.vector(res$design)), rep(2L, 4))
  expect_equal(unname(res$batches$files), c(4, 4))
  expect_equal(unname(res$batches$ref_files), c(1, 1))
})

test_that("a flowBunch is accepted as well as its pheno table", {
  fb <- flowBunch()
  fb@pheno <- design_pheno()
  expect_equal(fb_design_check(fb)$issues, fb_design_check(fb@pheno)$issues)
})

test_that("empty batch and condition are errors, unless not required", {
  p <- design_pheno(batch = c(NA, "", rep("b1", 6)),
                    condition = c(rep("a", 7), "  "),
                    batch_is_ref = rep(NA, 8))
  res <- fb_design_check(p)
  expect_false(res$ok)
  expect_setequal(checks(res), c("batch", "condition"))
  expect_match(res$issues$message[res$issues$check == "batch"], "2 file")
  relaxed <- fb_design_check(p, require_batch = FALSE, require_condition = FALSE)
  expect_true(relaxed$ok)
})

test_that("a missing column is an error only when it is required", {
  p <- design_pheno()
  p$batch <- NULL
  expect_equal(checks(fb_design_check(p)), "batch")
  expect_true(fb_design_check(p, require_batch = FALSE)$ok)
})

test_that("duplicated files are an error", {
  p <- design_pheno()
  p$file_name[2] <- p$file_name[1]
  res <- fb_design_check(p)
  expect_equal(checks(res), "files")
})

test_that("reference files and batches", {
  p <- design_pheno(file_is_ref = c("1", rep(NA, 7)))
  expect_true(fb_design_check(p)$ok)               # not required by default
  res <- fb_design_check(p, require_ref_file = TRUE)
  expect_equal(checks(res), "reference file")
  expect_match(res$issues$message, "b2")
  # any mark is accepted
  p$file_is_ref[5] <- "TRUE"
  expect_true(fb_design_check(p, require_ref_file = TRUE)$ok)
  p$file_is_ref[6] <- "no"
  expect_true(fb_design_check(p, require_ref_file = TRUE)$ok)
  # the reference batch must be flagged on a reference file
  q <- design_pheno(batch_is_ref = c(NA, "1", NA, NA, NA, NA, NA, NA))
  res <- fb_design_check(q, require_ref_batch = TRUE)
  expect_equal(checks(res), "reference batch")
  expect_match(res$issues$message, "f2.fcs")
  # nothing is checked about the reference batch when it is not required
  expect_equal(nrow(fb_design_check(q)$issues), 0)
  # flagged on a reference file: the other files of the batch are not concerned
  expect_true(fb_design_check(design_pheno(), require_ref_batch = TRUE)$ok)
  # none, or two reference batches
  none <- design_pheno(batch_is_ref = rep(NA, 8))
  expect_equal(nrow(fb_design_check(none)$issues), 0)
  expect_equal(checks(fb_design_check(none, require_ref_batch = TRUE)),
               "reference batch")
  two <- design_pheno(batch_is_ref = c("1", NA, NA, NA, "1", NA, NA, NA))
  expect_equal(nrow(fb_design_check(two)$issues), 0)
  expect_equal(checks(fb_design_check(two, require_ref_batch = TRUE)),
               "reference batch")
})

test_that("small groups, missing and uneven combinations are warnings", {
  res <- fb_design_check(design_pheno(), min_files = 5)
  expect_true(res$ok)
  expect_setequal(warns(res), "group size")
  # a condition absent from a batch
  p <- design_pheno(condition = c("ctrl", "ctrl", "treated", "treated",
                                  "ctrl", "ctrl", "ctrl", "ctrl"))
  res <- fb_design_check(p)
  expect_true(res$ok)
  expect_true("balance" %in% warns(res))
  expect_match(res$issues$message[res$issues$check == "balance"], "b2 / treated")
  # all the combinations present, with different numbers of files
  q <- design_pheno(condition = c("ctrl", "ctrl", "ctrl", "treated",
                                  "ctrl", "treated", "treated", "treated"))
  expect_equal(warns(fb_design_check(q)), "balance")
})

balance_of <- function(counts, ...) {
  # counts: matrix, batches in rows, conditions in columns
  dimnames(counts) <- list(paste0("b", seq_len(nrow(counts))),
                           c("ctrl", "treated", "other")[seq_len(ncol(counts))])
  fb_group_balance(as.table(counts), ...)
}

test_that("the status of a group relies on its ratio and on its size", {
  # 2 vs 1 is too small, 200 vs 100 is fine, 90 vs 10 is unbalanced
  res <- balance_of(rbind(c(2, 1), c(200, 100), c(90, 10)), min_group = 2)
  expect_equal(res$scope, c("b1", "b2", "b3", "(all)"))
  expect_equal(res$kind, c("batch", "batch", "batch", "overall"))
  expect_equal(res$status, c("fragile", "ok", "unbalanced", "ok"))
  expect_equal(res$ratio[1:3], c(2, 2, 9))
  expect_equal(res$n_min[1:3], c(1, 100, 10))
  expect_match(res$reason[3], "ratio 9.0")
  expect_equal(res$ratio[4], 292 / 111)   # (all): ctrl 292 vs treated 111
})

test_that("a condition without file is missing, with an infinite ratio", {
  res <- balance_of(rbind(c(4, 4, 4), c(4, 4, 0)))
  expect_equal(res$status, c("ok", "missing", "ok"))
  expect_equal(res$ratio[2], Inf)
  expect_equal(res$n_missing, c(0, 1, 0))
  expect_match(res$reason[2], "other")
})

test_that("a single condition or a single batch gives no ratio", {
  res <- balance_of(rbind(c(5), c(6)))
  expect_true(all(is.na(res$ratio)))
  expect_equal(res$status, rep("ok", 3))
  one <- balance_of(rbind(c(5, 5)))
  expect_equal(one$scope, "b1")                # no "(all)" row for one batch
})

test_that("cells are a diagnostic: flagged only when the files look fine", {
  files <- rbind(c(5, 5), c(5, 5))
  cells <- rbind(c(5000, 5000), c(50000, 5000))
  dimnames(cells) <- list(c("b1", "b2"), c("ctrl", "treated"))
  res <- fb_group_balance(as.table(files), as.table(cells))
  expect_equal(res$cells_ratio[1:2], c(1, 10))
  expect_equal(res$cells_flag, c(FALSE, TRUE, TRUE))   # (all): 55000 vs 10000
  # an unbalanced number of files is already reported: not flagged twice
  res <- fb_group_balance(as.table(rbind(c(20, 2), c(5, 5))),
                          as.table(rbind(c(1, 1000), c(5, 5))))
  expect_equal(res$status[1], "unbalanced")
  expect_false(res$cells_flag[1])
  # unknown cells: no cell ratio
  na <- fb_group_balance(as.table(files), as.table(cells * NA))
  expect_true(all(is.na(na$cells_ratio)))
  expect_false(any(na$cells_flag))
})

test_that("fb_design_check reports the group balance", {
  # 2 vs 1 file in each batch: fragile
  p <- design_pheno(condition = c("ctrl", "ctrl", "ctrl", "treated",
                                  "ctrl", "treated", "treated", "treated"))
  res <- fb_design_check(p, min_group = 2)
  expect_equal(res$balance$status[1:2], c("fragile", "fragile"))
  expect_match(res$issues$message[res$issues$check == "balance"], "b1 \\(1\\)")
  expect_equal(unname(res$batches$max_group_ratio), c(3, 3))
  # a large unbalance
  q <- design_pheno(
    batch = rep("b1", 8),
    condition = c(rep("ctrl", 6), rep("treated", 2)),
    batch_is_ref = c("1", rep(NA, 7)))
  res <- fb_design_check(q, max_group_ratio = 2)
  expect_equal(res$balance$status, "unbalanced")
  expect_match(res$issues$message[res$issues$check == "balance"], "3.0")
  expect_true(fb_design_check(q, max_group_ratio = 3)$ok)
  expect_equal(nrow(fb_design_check(q, max_group_ratio = 3)$issues), 0)
  # cells that differ between conditions while the files are balanced
  r <- design_pheno(TOT = rep(c(1000L, 1000L, 20000L, 20000L), 2))
  res <- fb_design_check(r)
  expect_equal(warns(res), "group cells")
  expect_equal(warns(fb_design_check(r, count_ratio = 50)), character(0))
})

test_that("batch and condition that cannot be separated are reported", {
  p <- design_pheno(condition = rep(c("ctrl", "treated"), each = 4))
  expect_true("confounding" %in% warns(fb_design_check(p)))
  # each condition in one batch, each batch with two conditions
  q <- design_pheno(condition = c("a", "a", "b", "b", "c", "c", "d", "d"))
  expect_true("confounding" %in% warns(fb_design_check(q)))
  expect_false("confounding" %in% warns(fb_design_check(design_pheno())))
})

test_that("very different numbers of cells between batches are a warning", {
  p <- design_pheno(TOT = c(rep(1000L, 4), rep(10000L, 4)))
  expect_equal(warns(fb_design_check(p)), "cells")
  expect_equal(warns(fb_design_check(p, count_ratio = 20)), character(0))
  expect_equal(unname(fb_design_check(p)$batches$cells), c(4000, 40000))
})

test_that("fb_diff_table lists the changed cells whatever the order", {
  old <- data.frame(file_name = c("a", "b", "c"), batch = c(NA, NA, "x"),
                    n = c(1, 2.5, 3), stringsAsFactors = FALSE)
  new <- data.frame(file_name = c("c", "a", "b"), batch = c("y", "B", ""),
                    n = c(3, 1, 2.5000000001), stringsAsFactors = FALSE)
  d <- fb_diff_table(old, new, "file_name")
  expect_equal(d$changes$key, c("a", "c"))
  expect_equal(d$changes$column, c("batch", "batch"))
  expect_equal(d$changes$old, c(NA, "x"))
  expect_equal(d$changes$new, c("B", "y"))
  expect_length(d$added, 0)
  expect_length(d$removed, 0)
})

test_that("fb_diff_table reports rows and columns that appear or disappear", {
  old <- data.frame(k = c("a", "b"), v = 1:2, old_only = "x")
  new <- data.frame(k = c("b", "c", "c"), v = c(2L, 3L, 3L), new_only = "y")
  d <- fb_diff_table(old, new, "k")
  expect_equal(nrow(d$changes), 0)
  expect_equal(d$added, "c")
  expect_equal(d$removed, "a")
  expect_equal(d$columns_added, "new_only")
  expect_equal(d$columns_removed, "old_only")
  expect_equal(d$duplicated, "c")
  expect_error(fb_diff_table(old, new, "nope"), "key column")
})

test_that("dates and numbers read back from a spreadsheet are not changes", {
  old <- data.frame(k = "a", day = as.Date("2024-03-05"), n = 0.1 + 0.2,
                    when = "2024-03-05 10:11:12", stringsAsFactors = FALSE)
  new <- data.frame(
    k = "a", day = as.POSIXct("2024-03-05", tz = "UTC"), n = "0.3",
    when = "2024-03-05 10:11:12", stringsAsFactors = FALSE)
  expect_equal(nrow(fb_diff_table(old, new, "k")$changes), 0)
  new$day <- as.POSIXct("2024-03-06", tz = "UTC")
  d <- fb_diff_table(old, new, "k")
  expect_equal(d$changes$column, "day")
  expect_equal(d$changes$new, "2024-03-06")
})
