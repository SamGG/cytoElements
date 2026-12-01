# Transformations of the channels as a table, and a cofactor suggested from the
# cells. Synthetic objects only.

fb_panel <- function() {
  fb <- flowBunch()
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "CD3", "CD4", "Time"),
    antigen = c("FSC-A", "CD3", "CD4", "Time"),
    stringsAsFactors = FALSE
  )
  fb
}

fb_with_tr <- function() {
  suppressMessages(fb_tr_set_params(fb_panel(), "asinh", 5))
}

test_that("the methods are listed, and an unknown one is refused with the list", {
  expect_setequal(fb_tr_methods(), c("none", "asinh"))
  expect_error(tr_apply(1, "logicle"), "not implemented.*none, asinh")
})

test_that("tr_apply transforms and goes back", {
  x <- c(-50, 0, 10, 1000)
  y <- tr_apply(x, "asinh", 150)
  expect_equal(y, asinh(x / 150))
  expect_equal(tr_apply(y, "asinh", 150, reverse = TRUE), x)
  expect_equal(tr_apply(x, "none"), x)
  expect_error(tr_apply(x, "asinh", 0), "above 0")
  expect_error(tr_apply(x, "asinh", "abc"), "above 0")
  expect_error(tr_apply(x, "asinh", NA), "above 0")
})

test_that("the table lists the marker channels only, as none when nothing is set", {
  tab <- fb_tr_get_table(fb_with_tr())
  expect_equal(tab$channel, c("CD3", "CD4"))
  expect_equal(tab$method, c("asinh", "asinh"))
  expect_equal(tab$params, c(5, 5))
  none <- fb_tr_get_table(fb_panel())
  expect_equal(none$method, c("none", "none"))
  expect_true(all(is.na(none$params)))
  all_channels <- fb_tr_get_table(fb_with_tr(), markers_only = FALSE)
  expect_equal(all_channels$channel, c("FSC-A", "CD3", "CD4", "Time"))
  expect_equal(all_channels$method[c(1, 4)], c("none", "none"))
})

test_that("setting the table changes the listed channels only, panel and functions", {
  fb <- fb_with_tr()
  tab <- data.frame(channel = "CD4", method = "asinh", params = 150)
  out <- fb_tr_set_table(fb, tab)
  expect_equal(fb_tr_get_table(out)$params, c(5, 150))
  expect_equal(out@options$transforms[["CD4"]](300), asinh(2))
  expect_equal(out@options$revtransforms[["CD4"]](asinh(2)), 300)
  expect_equal(out@options$transforms[["CD3"]](10), asinh(2))            # untouched: 10 / 5
  expect_equal(length(out@histo), length(fb@histo) + 1)
  expect_match(out@histo[[length(out@histo)]], "CD4 asinh 150")
})

test_that("a channel can be set to none, and a table can start from nothing", {
  out <- fb_tr_set_table(fb_with_tr(), data.frame(channel = "CD3", method = "none", params = 7))
  expect_equal(fb_tr_get_table(out)$method, c("none", "asinh"))
  expect_true(is.na(fb_tr_get_table(out)$params[1]))                # the params of none are dropped
  expect_equal(out@options$transforms[["CD3"]](3), 3)
  fresh <- fb_tr_set_table(fb_panel(), data.frame(channel = c("CD3", "CD4"),
                                                  method = "asinh", params = c(100, 1e5)))
  expect_equal(fb_tr_get_table(fresh)$params, c(100, 1e5))             # no scientific text problem
  expect_equal(fresh@options$transforms[["CD4"]](1e5), asinh(1))
})

test_that("a wrong table changes nothing and says what is wrong", {
  fb <- fb_with_tr()
  bad <- function(tab, pattern) expect_error(fb_tr_set_table(fb, tab), pattern)
  bad(data.frame(channel = "CD3", method = "asinh"), "lacks the column")
  bad(data.frame(channel = "CD9", method = "asinh", params = 5), "Not in the panel.*CD9")
  bad(data.frame(channel = c("CD3", "CD3"), method = "asinh", params = 5), "once: CD3")
  bad(data.frame(channel = "CD3", method = "asinh", params = -1), "CD3: .*above 0")
  bad(data.frame(channel = "CD3", method = "logicle", params = 1), "CD3: .*not implemented")
  # the first row is fine, the second is not: the first is not applied
  tab <- data.frame(channel = c("CD3", "CD4"), method = "asinh", params = c(99, 0))
  expect_error(fb_tr_set_table(fb, tab), "CD4")
  expect_equal(fb_tr_get_table(fb)$params, c(5, 5))
})

test_that("rebuilding the functions from the panel still works for asinh and none", {
  fb <- fb_with_tr()
  fb@panel$transf_method[3] <- "none"
  fb <- suppressMessages(fb_tr_update_from_panel(fb))
  expect_equal(fb@options$transforms[["CD3"]](10), asinh(2))
  expect_equal(fb@options$transforms[["CD4"]](10), 10)
  fb@panel$transf_method[2] <- "biexp"
  expect_error(suppressMessages(fb_tr_update_from_panel(fb)), "not implemented")
})

test_that("a cofactor is suggested from the negative values", {
  set.seed(1)
  x <- c(rnorm(5000, 0, 100), rnorm(5000, 5000, 1000))   # a negative population of spread 100
  s <- tr_suggest_cofactor(x)
  expect_true(s > 100 && s < 300)                          # about 2 x the spread of the negatives
  expect_equal(s, signif(s, 3))
  expect_equal(tr_suggest_cofactor(x, width = 1) * 2, tr_suggest_cofactor(x, width = 2), tolerance = 0.01)
  expect_true(is.na(tr_suggest_cofactor(abs(x))))          # no negative value
  expect_equal(tr_suggest_cofactor(c(-1, 5, 6), default = 150), 150)
  expect_equal(tr_suggest_cofactor(c(NA, Inf, rep(-3, 60))), 6)   # not finite values are ignored
})

test_that("cofactors are suggested for the loaded cells of a flowBunch", {
  set.seed(2)
  fb <- fb_with_tr()
  expect_error(fb_tr_suggest_cofactors(fb), "No cells loaded")
  fb@exprs <- data.frame(
    CD3 = rnorm(2000, 0, 50), CD4 = abs(rnorm(2000, 100, 10)),
    file_no = 1L, cell_no = seq_len(2000)
  )
  s <- fb_tr_suggest_cofactors(fb)
  expect_named(s, c("CD3", "CD4"))
  expect_true(s[["CD3"]] > 50 && s[["CD3"]] < 150)
  expect_true(is.na(s[["CD4"]]))
  expect_named(fb_tr_suggest_cofactors(fb, "CD3"), "CD3")
  expect_error(fb_tr_suggest_cofactors(fb, "CD9"), "not in the loaded cells", ignore.case = TRUE)
})
