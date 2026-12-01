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


# ---- the offset of asinh, and the display limits

test_that("asinh has an offset: (x - offset) / cofactor, and it goes back", {
  x <- c(-300, 0, 150, 5000)
  expect_equal(tr_apply(x, "asinh", 100, offset = 150), asinh((x - 150) / 100))
  y <- tr_apply(x, "asinh", 100, offset = 150)
  expect_equal(tr_apply(y, "asinh", 100, reverse = TRUE, offset = 150), x)
  expect_equal(tr_apply(x, "asinh", 100), asinh(x / 100))               # default: no offset
  expect_equal(tr_apply(x, "asinh", 100, offset = NA), asinh(x / 100))  # NA is the default
  expect_error(tr_apply(x, "asinh", 100, offset = Inf), "finite")
  expect_error(tr_apply(x, "asinh", 100, shift = 1), "unknown parameter.*shift")
  expect_equal(tr_apply(x, "none"), x)
})

test_that("the table has an offset column: 0 when not set, NA for none", {
  tab <- fb_tr_get_table(fb_with_tr())
  expect_equal(tab$offset, c(0, 0))
  none <- fb_tr_get_table(fb_panel())
  expect_true(all(is.na(none$offset)))
  expect_false(any(c("x_min", "c_max") %in% colnames(tab)))
  expect_named(fb_tr_get_table(fb_with_tr(), limits = TRUE),
               c("channel", "antigen", "method", "params", "offset",
                 "x_min", "x_max", "c_min", "c_max"))
})

test_that("an offset is set with the table, and the functions use it", {
  fb <- fb_with_tr()
  out <- fb_tr_set_table(fb, data.frame(channel = "CD3", method = "asinh", params = 100,
                                        offset = 150))
  expect_equal(fb_tr_get_table(out)$offset, c(150, 0))
  expect_equal(out@options$transforms[["CD3"]](350), asinh(2))
  expect_equal(out@options$revtransforms[["CD3"]](asinh(2)), 350)
  expect_equal(out@options$transforms[["CD4"]](10), asinh(2))             # untouched
  expect_equal(out@panel$transf_offset[2:3], c(150, NA))     # NA: not set, so the default 0
  expect_match(out@histo[[length(out@histo)]], "CD3 asinh 100 offset 150")
})

test_that("a table without an offset column keeps the offset; with NA it is 0", {
  fb <- fb_tr_set_table(fb_with_tr(), data.frame(channel = "CD3", method = "asinh",
                                                 params = 100, offset = 150))
  kept <- fb_tr_set_table(fb, data.frame(channel = c("CD3", "CD4"), method = "asinh",
                                         params = c(80, 5)))
  expect_equal(fb_tr_get_table(kept)$offset, c(150, 0))
  expect_equal(fb_tr_get_table(kept)$params, c(80, 5))
  expect_equal(kept@options$transforms[["CD3"]](230), asinh(1))
  reset <- fb_tr_set_table(fb, data.frame(channel = "CD3", method = "asinh",
                                          params = 100, offset = NA))
  expect_equal(fb_tr_get_table(reset)$offset[1], 0)
  # none drops the offset, and coming back to asinh starts from 0
  none <- fb_tr_set_table(fb, data.frame(channel = "CD3", method = "none", params = NA))
  expect_true(is.na(fb_tr_get_table(none)$offset[1]))
  back <- fb_tr_set_table(none, data.frame(channel = "CD3", method = "asinh", params = 100))
  expect_equal(fb_tr_get_table(back)$offset[1], 0)
})

test_that("a wrong offset changes nothing and names the channel", {
  fb <- fb_with_tr()
  expect_error(
    fb_tr_set_table(fb, data.frame(channel = c("CD3", "CD4"), method = "asinh",
                                   params = 100, offset = c(1, Inf))),
    "CD4: .*finite")
  expect_false("transf_offset" %in% colnames(fb@panel))
})

test_that("the display limits are set when the columns are given, and kept otherwise", {
  fb <- fb_with_tr()
  out <- fb_tr_set_table(fb, data.frame(
    channel = c("CD3", "CD4"), method = "asinh", params = 5,
    x_min = c(-1, NA), x_max = c(6, 7), c_min = 0, c_max = 5))
  tab <- fb_tr_get_table(out, limits = TRUE)
  expect_equal(tab$x_min, c(-1, NA))
  expect_equal(tab$x_max, c(6, 7))
  expect_equal(tab$c_max, c(5, 5))
  # a later table without limits leaves them alone
  again <- fb_tr_set_table(out, data.frame(channel = "CD3", method = "asinh", params = 9))
  expect_equal(fb_tr_get_table(again, limits = TRUE)$x_max, c(6, 7))
  # a given column replaces them, NA is no limit
  clear <- fb_tr_set_table(out, data.frame(channel = "CD3", method = "asinh", params = 9,
                                           x_max = NA))
  expect_equal(fb_tr_get_table(clear, limits = TRUE)$x_max, c(NA, 7))
  expect_match(out@histo[[length(out@histo)]], "limits: x_min, x_max, c_min, c_max")
})

test_that("wrong limits are refused", {
  fb <- fb_with_tr()
  expect_error(fb_tr_set_table(fb, data.frame(channel = "CD3", method = "asinh", params = 5,
                                              x_min = 6, x_max = 1)), "x_min must be below x_max: CD3")
  expect_error(fb_tr_set_table(fb, data.frame(channel = "CD3", method = "asinh", params = 5,
                                              c_min = 3, c_max = 3)), "c_min must be below c_max")
  expect_error(fb_tr_set_table(fb, data.frame(channel = "CD3", method = "asinh", params = 5,
                                              x_min = "low")), "x_min: a limit must be a finite number")
  # a limit given for one column only is checked against the panel
  one <- fb_tr_set_table(fb, data.frame(channel = "CD3", method = "asinh", params = 5, x_max = 2))
  expect_error(fb_tr_set_table(one, data.frame(channel = "CD3", method = "asinh", params = 5,
                                               x_min = 3)), "x_min must be below x_max")
  expect_false("x_min" %in% colnames(fb@panel))
})

test_that("offset and limits survive writing the flowBunch and opening it again", {
  dir <- new_dir()
  fb <- fb_for(dir, dir, c("a.fcs", "b.fcs"))
  fb@panel <- data.frame(fcs_colname = c("CD3", "CD4"), antigen = c("CD3", "CD4"),
                         stringsAsFactors = FALSE)
  fb <- suppressMessages(fb_tr_set_params(fb, "asinh", 5))
  fb <- fb_tr_set_table(fb, data.frame(channel = "CD4", method = "asinh", params = 80,
                                       offset = 40, x_min = -1, x_max = 6))
  invisible(fb_write(fb))
  for (from in c("phenopanel", "rdata")) {
    back <- suppressWarnings(suppressMessages(
      fb_open(project_dir = dir, from = from, check_fcs = FALSE)))
    tab <- fb_tr_get_table(back, limits = TRUE)
    expect_equal(tab$offset, c(0, 40), info = from)
    expect_equal(tab$x_max, c(NA, 6), info = from)
    expect_equal(back@options$transforms[["CD4"]](120), asinh(1), info = from)
  }
})

test_that("a panel without the offset column behaves as before", {
  fb <- fb_with_tr()
  expect_false("transf_offset" %in% colnames(fb@panel))
  expect_equal(fb@options$transforms[["CD3"]](10), asinh(2))
  fb@panel$transf_offset <- c(NA, 100, 0, NA)                      # a panel with the column
  fb <- suppressMessages(fb_tr_update_from_panel(fb))
  expect_equal(fb@options$transforms[["CD3"]](110), asinh((110 - 100) / 5))
  expect_equal(fb@options$transforms[["CD4"]](10), asinh(2))
})
