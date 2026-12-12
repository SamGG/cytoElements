# Export of the sampled cells to FCS files. Synthetic FCS files, see
# helper-fcs.R: the CD3 value of an event is its row (+ 10000 per file after
# the first).

# four files: batches b1, b1, b2, b2; conditions c1, c2, c1, c2
fb_four <- function(env = parent.frame()) {
  dir <- new_dir(env)
  fb <- fb_for(dir, dir, make_event_files(dir, paste0("f", 1:4, ".fcs")))
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "CD3"), antigen = c("FSC-A", "CD3")
  )
  fb@pheno$sample_id <- paste0("s", 1:4)
  fb@pheno$batch <- c("b1", "b1", "b2", "b2")
  fb@pheno$condition <- c("c1", "c2", "c1", "c2")
  fb@pheno$plan <- c(100L, 200L, 300L, 400L)
  fb@options$do_compensate <- FALSE
  fb@storage$basen <- "demo"
  list(fb = fb, out = file.path(dir, "out"))
}

read_all <- function(files) {
  stats::setNames(lapply(files, function(f) {
    flowCore::exprs(flowCore::read.FCS(f, transformation = FALSE))
  }), basename(files))
}

export <- function(x, ...) {
  suppressMessages(fb_export_fcs(
    x$fb, "plan", x$out, seed = 3L, verbose = 0, ...
  ))
}

test_that("one file for all the cells, with the numbers and the codes", {
  x <- fb_four()
  res <- export(x, by = "all")
  expect_equal(basename(res$files), "demo_all.fcs")
  m <- read_all(res$files)[[1]]
  expect_equal(unname(colnames(m)),
               c("FSC-A", "CD3", "file_no", "cell_no", "batch_no", "condition_no"))
  expect_equal(nrow(m), 1000)
  expect_equal(as.vector(table(m[, "file_no"])), c(100L, 200L, 300L, 400L))
  # cell_no is the row of the event in its file
  expect_equal(as.vector(m[, "cell_no"]),
               as.vector(m[, "CD3"] - 10000 * (m[, "file_no"] - 1)),
               tolerance = 1e-4)
  # codes: alphabetical the first time
  expect_equal(unique(m[, c("file_no", "batch_no", "condition_no")]),
               cbind(file_no = 1:4, batch_no = c(1, 1, 2, 2),
                     condition_no = c(1, 2, 1, 2)), ignore_attr = TRUE)
  expect_equal(res$manifest$obtained, c(100L, 200L, 300L, 400L))
  expect_equal(res$manifest$planned, res$manifest$obtained)
  expect_equal(unique(res$manifest$compensation), "not requested")
})

test_that("grouping by batch, condition or file gives the same cells", {
  x <- fb_four()
  whole <- read_all(export(x, by = "all")$files)[[1]]
  key <- function(m) paste(m[, "file_no"], m[, "cell_no"])
  for (by in c("batch", "condition", "file")) {
    x <- fb_four()
    res <- export(x, by = by)
    parts <- read_all(res$files)
    expect_length(parts, c(batch = 2, condition = 2, file = 4)[[by]])
    stacked <- do.call(rbind, unname(parts))
    expect_setequal(key(stacked), key(whole))
    expect_equal(sum(vapply(parts, nrow, 1L)), 1000L)
  }
  x <- fb_four()
  expect_equal(sort(basename(export(x, by = "batch")$files)),
               c("demo_b1.fcs", "demo_b2.fcs"))
  x <- fb_four()
  expect_equal(sort(basename(export(x, by = "file")$files)),
               paste0("f", 1:4, "_sampled.fcs"))
})

test_that("the dictionary is kept, never renumbered, and grows", {
  x <- fb_four()
  res <- export(x, by = "all")
  dict <- res$dictionary
  expect_equal(names(dict), c("pheno_col", "fcs_colname", "level", "label"))
  expect_equal(dict$label[dict$fcs_colname == "batch_no"], c("b1", "b2"))
  expect_equal(dict$label[dict$fcs_colname == "file_no"], paste0("s", 1:4))
  expect_equal(dict$pheno_col[dict$fcs_colname == "file_no"], rep("sample_id", 4))
  expect_equal(res$fb@label, dict)

  # the batches are renamed, a new one is added: the old codes stay
  fb2 <- res$fb
  fb2@pheno$batch <- c("b2", "b2", "a0", "a0")
  r2 <- suppressMessages(fb_export_fcs(
    fb2, "plan", file.path(dirname(x$out), "out2"), seed = 3L, verbose = 0
  ))
  b <- r2$dictionary[r2$dictionary$fcs_colname == "batch_no", ]
  expect_equal(b$level[match(c("b1", "b2", "a0"), b$label)], c(1L, 2L, 3L))
  m <- read_all(r2$files)[[1]]
  expect_equal(unique(m[, c("file_no", "batch_no")]),
               cbind(file_no = 1:4, batch_no = c(2, 2, 3, 3)),
               ignore_attr = TRUE)
})

test_that("the Astrolabe files hold one CSV per channel", {
  x <- fb_four()
  adir <- file.path(dirname(x$out), "astro")
  res <- export(x, by = "all", astrolabe_dir = adir)
  expect_setequal(basename(res$astrolabe),
                  c("batch_no.csv", "condition_no.csv", "file_no.csv"))
  b <- utils::read.csv(file.path(adir, "batch_no.csv"))
  expect_equal(names(b), c("value", "label"))
  expect_equal(b$value, 1:2)
  expect_equal(b$label, c("b1", "b2"))
  head1 <- readLines(file.path(adir, "batch_no.csv"), n = 1, warn = FALSE)
  expect_equal(head1, "\"value\",\"label\"")
  expect_false(startsWith(readBin(file.path(adir, "batch_no.csv"), "raw", 3)
                          |> as.character() |> paste(collapse = ""), "efbbbf"))
  expect_error(fb_astrolabe_export(res$fb, adir, "nope"), "No labels")
})

test_that("the seed gives the same cells, and the events do not depend on the group", {
  x <- fb_four()
  a <- read_all(export(x, by = "all")$files)[[1]]
  x <- fb_four()
  again <- suppressMessages(fb_export_fcs(
    x$fb, "plan", x$out, by = "all", seed = 4L, verbose = 0))
  b <- read_all(again$files)[[1]]
  expect_false(isTRUE(all.equal(a[, "cell_no"], b[, "cell_no"])))
  # the same events as the loader, for the same seed
  fbl <- suppressMessages(fb_load_cells(
    x$fb, sampling = "counts", counts_col = "plan", seed = 4L, verbose = 0))
  expect_equal(fbl@exprs$cell_no, as.vector(b[, "cell_no"]))
  # without a seed, one is drawn and returned
  x <- fb_four()
  r <- suppressMessages(fb_export_fcs(x$fb, "plan", x$out, verbose = 0))
  expect_true(is.numeric(r$seed))
})

test_that("each file is compensated with its own matrix", {
  x <- fb_four()
  fb <- x$fb
  fb@options$do_compensate <- TRUE
  # file 1 gets a matrix, the others none
  p <- fb@pheno$file_name[1]
  ff <- flowCore::read.FCS(p, transformation = FALSE)
  spill <- matrix(c(1, 0.2, 0, 1), 2, dimnames = list(NULL, c("FSC-A", "CD3")))
  ff@description[["SPILL"]] <- spill
  flowCore::write.FCS(ff, p)
  x$fb <- fb
  expect_warning(res <- export(x, by = "all"), "3 file\\(s\\) exported without")
  expect_equal(res$manifest$compensation,
               c("applied", "no matrix", "no matrix", "no matrix"))
  m <- read_all(res$files)[[1]]
  raw <- flowCore::exprs(flowCore::read.FCS(p, transformation = FALSE))
  one <- m[m[, "file_no"] == 1, ]
  expect_equal(unname(one[, c("FSC-A", "CD3")]),
               unname((raw[one[, "cell_no"], ] %*% solve(spill))),
               tolerance = 1e-3)
  # the other files are exported as they are
  two <- m[m[, "file_no"] == 2, ]
  expect_equal(as.vector(two[, "CD3"]), as.vector(two[, "cell_no"] + 10000))
  # and the file says they are not all compensated
  kw <- flowCore::read.FCS(res$files, transformation = FALSE)@description
  expect_equal(kw$CYTOELEMENTS_COMPENSATED, "FALSE")
})

test_that("a problem stops the export and leaves nothing on disk", {
  x <- fb_four()
  expect_error(export(x, by = "all", annotate = "nope"), "Not in pheno")
  expect_error(export(x, by = "all", annotate = "cell_no"), "added by the export")
  expect_error(export(x, by = "batch", batch_col = "zzz"), "needs a column")
  expect_false(dir.exists(x$out))

  too_many <- fb_four()
  too_many$fb@pheno$plan <- c(100L, 200L, 300L, 2500L)
  expect_error(export(too_many, by = "batch"), "fewer than the 2500 planned")
  expect_equal(list.files(too_many$out), character(0))     # the first file was removed

  clash <- fb_four()
  clash$fb@panel <- rbind(clash$fb@panel, data.frame(fcs_colname = "batch_no",
                                                    antigen = "batch_no"))
  expect_error(export(clash, by = "all"), "used twice: batch_no")

  gone <- fb_four()
  unlink(gone$fb@pheno$file_name[2])
  expect_error(export(gone, by = "all"), "not found")

  nochan <- fb_four()
  nochan$fb@panel <- rbind(nochan$fb@panel,
                           data.frame(fcs_colname = "XYZ", antigen = "XYZ"))
  expect_error(export(nochan, by = "all"), "channels are not found: XYZ")

  again <- fb_four()
  export(again, by = "all")
  expect_error(export(again, by = "all"), "File\\(s\\) exist")
  expect_silent(export(again, by = "all", overwrite = TRUE))
})

test_that("files with no cell planned are not read, and an unused channel clash is caught", {
  x <- fb_four()
  x$fb@pheno$plan <- c(100L, 0L, 300L, 400L)
  unlink(x$fb@pheno$file_name[2])
  res <- export(x, by = "all")
  expect_equal(res$manifest$obtained, c(100L, 0L, 300L, 400L))
  expect_equal(res$manifest$compensation[2], "not read")
  expect_true(is.na(res$manifest$output[2]))
  expect_error(fb_export_fcs(x$fb, "plan", x$out, by = "file",
                             overwrite = TRUE, seed = 1L, verbose = 0,
                             annotate = c("batch", "batch_no")), "Not in pheno")
})

test_that("condition by batch makes one file for each combination, with the same cells", {
  x <- fb_four()
  whole <- read_all(export(x, by = "all")$files)[[1]]
  res <- export(x, by = "condition_batch")
  expect_equal(sort(basename(res$files)), sort(c(
    "demo_c1_b1.fcs", "demo_c1_b2.fcs", "demo_c2_b1.fcs", "demo_c2_b2.fcs")))
  parts <- read_all(res$files)
  together <- do.call(rbind, parts)
  together <- together[order(together[, "file_no"], together[, "cell_no"]), ]
  whole <- whole[order(whole[, "file_no"], whole[, "cell_no"]), ]
  expect_equal(unname(together), unname(whole))
  expect_true(all(is.na(res$manifest$excluded)))

  # two files of the same combination go together, a missing one gives no file
  y <- fb_four()
  y$fb@pheno$condition <- c("c1", "c1", "c1", "c2")
  res <- export(y, by = "condition_batch")
  expect_length(res$files, 3)
  expect_equal(sum(res$manifest$output == "demo_c1_b1.fcs"), 2)
  expect_error(export(y, by = "condition_batch", batch_col = "zzz",
                      overwrite = TRUE), "needs a column")
})

test_that("a file with an empty value in a column of the grouping is left out", {
  # the temporary folder lasts as long as the test, not as this helper
  here <- environment()
  empty <- function() {
    x <- fb_four(here)
    x$fb@pheno$condition[2] <- ""
    x$fb@pheno$batch[3] <- NA
    x
  }
  expected <- list(
    condition_batch = c(NA, "empty condition", "empty batch", NA),
    condition = c(NA, "empty condition", NA, NA),
    batch = c(NA, NA, "empty batch", NA)
  )
  for (by in names(expected)) {
    x <- empty()
    # a left out file is not even looked for
    gone <- which(!is.na(expected[[by]]))
    unlink(x$fb@pheno$file_name[gone])
    expect_warning(
      res <- export(x, by = by, annotate = character(0), exclude_empty = TRUE),
      paste(length(gone), "file\\(s\\) left out"))
    expect_equal(res$manifest$excluded, as.character(expected[[by]]))
    expect_equal(res$manifest$obtained,
                 ifelse(is.na(expected[[by]]), c(100L, 200L, 300L, 400L), 0L))
    expect_true(all(is.na(res$manifest$output[gone])))
    expect_false(any(grepl("NA", basename(res$files))))
  }
  # "all" and "file" leave no file out
  for (by in c("all", "file")) {
    res <- export(empty(), by = by, annotate = character(0),
                  exclude_empty = TRUE)
    expect_equal(res$manifest$obtained, c(100L, 200L, 300L, 400L))
  }
  both <- empty()
  both$fb@pheno$batch[2] <- " "
  expect_warning(
    res <- export(both, by = "condition_batch", annotate = character(0),
                  exclude_empty = TRUE))
  expect_equal(res$manifest$excluded[2], "empty condition and batch")
  # an appended column never leaves a file out
  expect_silent(res <- export(empty(), by = "all", exclude_empty = TRUE))
  expect_equal(res$manifest$obtained, c(100L, 200L, 300L, 400L))
})

test_that("nothing left to export is an error", {
  x <- fb_four()
  x$fb@pheno$batch <- ""
  expect_error(export(x, by = "batch", exclude_empty = TRUE),
               "No file left to export")
  expect_false(dir.exists(x$out))
})

test_that("an empty value has the code 0 and the label NA", {
  x <- fb_four()
  x$fb@pheno$condition <- c("c1", "", "NA", NA)
  adir <- file.path(x$out, "astrolabe")
  res <- export(x, by = "all", astrolabe_dir = adir)
  m <- read_all(res$files)[[1]]
  code <- tapply(m[, "condition_no"], m[, "file_no"], unique)
  expect_equal(as.vector(code), c(1, 0, 0, 0))
  d <- res$dictionary[res$dictionary$fcs_colname == "condition_no", ]
  expect_equal(d$level[order(d$level)], c(0L, 1L))
  expect_equal(d$label[order(d$level)], c("NA", "c1"))
  csv <- utils::read.csv(file.path(adir, "condition_no.csv"),
                         na.strings = character(0))
  expect_equal(csv$value, c(0L, 1L))
  expect_equal(csv$label, c("NA", "c1"))

  # a later export keeps the codes, and the row of NA stays once
  again <- res$fb
  again@pheno$condition <- c("c1", "a0", "", "c1")
  y <- list(fb = again, out = file.path(x$out, "later"))
  d <- export(y, by = "all")$dictionary
  d <- d[d$fcs_colname == "condition_no", ]
  expect_equal(d$level[match(c("NA", "c1", "a0"), d$label)], c(0L, 1L, 2L))
  expect_equal(sum(d$label == "NA"), 1)
})

test_that("empty values of the grouping make the group NA", {
  x <- fb_four()
  x$fb@pheno$condition[2] <- ""
  x$fb@pheno$batch[3] <- "NA"
  expected <- list(
    condition = c("demo_c1.fcs", "demo_NA.fcs", "demo_c2.fcs"),
    batch = c("demo_b1.fcs", "demo_b2.fcs", "demo_NA.fcs"),
    condition_batch = c("demo_c1_b1.fcs", "demo_NA_b1.fcs",
                        "demo_c1_NA.fcs", "demo_c2_b2.fcs")
  )
  for (by in names(expected)) {
    expect_silent(res <- export(x, by = by, overwrite = TRUE))
    expect_setequal(basename(res$files), expected[[by]])
    expect_equal(sum(res$manifest$obtained), 1000L)
    expect_true(all(is.na(res$manifest$excluded)))
  }
  expect_equal(res$manifest$group[2], "NA / b1")
  # a count of 0 leaves a file out, whatever the grouping
  x$fb@pheno$plan[2] <- 0L
  res <- export(x, by = "condition", overwrite = TRUE)
  expect_false("demo_NA.fcs" %in% basename(res$files))
})

test_that("two groups never share a file name", {
  x <- fb_four()
  x$fb@pheno$condition <- c("a_b", "a", "a_b", "a")
  x$fb@pheno$batch <- c("c", "b_c", "c", "b_c")
  expect_error(export(x, by = "condition_batch"),
               "same file name: a / b_c, a_b / c")
  expect_false(dir.exists(x$out))
  y <- fb_four()
  y$fb@pheno$condition <- c("Ctrl", "ctrl", "Ctrl", "ctrl")
  expect_error(export(y, by = "condition"),
               "same file name: (Ctrl, ctrl|ctrl, Ctrl)")
})

test_that("the cells are kept in the flowBunch, whatever the grouping", {
  x <- fb_four()
  res <- export(x, by = "all")
  cells <- res$fb@exprs
  expect_equal(names(cells), c("FSC-A", "CD3", "file_no", "cell_no"))
  expect_equal(as.vector(table(cells$file_no)), c(100L, 200L, 300L, 400L))
  expect_type(cells$file_no, "integer")
  expect_false(res$fb@options$transformed)
  # the same cells, in the same order, as the FCS file
  m <- read_all(res$files)[[1]]
  expect_equal(cells$cell_no, as.vector(m[, "cell_no"]))
  expect_equal(cells$CD3, as.vector(m[, "CD3"]), tolerance = 1e-6)
  # FSC-A is random in each set of synthetic files: CD3 tells the event
  same <- c("CD3", "file_no", "cell_no")
  for (by in c("file", "condition_batch")) {
    y <- fb_four()
    expect_equal(export(y, by = by)$fb@exprs[same], cells[same])
  }
  # and as the loader, for the same seed
  fbl <- suppressMessages(fb_load_cells(
    x$fb, sampling = "counts", counts_col = "plan", seed = 3L, verbose = 0))
  expect_equal(fbl@exprs$cell_no, cells$cell_no)
})

test_that("without outdir the cells are only kept", {
  x <- fb_four()
  whole <- export(x, by = "all")$fb@exprs
  y <- fb_four()
  res <- suppressMessages(fb_export_fcs(
    y$fb, "plan", NULL, by = "condition", seed = 3L, verbose = 0,
    astrolabe_dir = file.path(dirname(y$out), "astro")
  ))
  expect_length(res$files, 0)
  expect_length(res$astrolabe, 0)
  expect_false(dir.exists(y$out))
  expect_false(dir.exists(file.path(dirname(y$out), "astro")))
  same <- c("CD3", "file_no", "cell_no")
  expect_equal(res$fb@exprs[same], whole[same])
  expect_true(all(is.na(res$manifest$output)))
  expect_equal(res$manifest$obtained, c(100L, 200L, 300L, 400L))
  # the file names are in the dictionary, no pheno column is appended
  expect_equal(unique(res$dictionary$fcs_colname), "file_no")
  # a grouping column that does not exist is not needed
  z <- fb_four()
  expect_silent(suppressMessages(fb_export_fcs(
    z$fb, "plan", NULL, by = "batch", batch_col = "nope", seed = 3L,
    verbose = 0
  )))
})

test_that("transformed cells are kept transformed, and written with them", {
  x <- fb_four()
  x$fb@options$transforms <- list(CD3 = function(v) v / 10)
  res <- export(x, by = "all", transform = TRUE)
  cells <- res$fb@exprs
  expect_true(res$fb@options$transformed)
  expect_equal(cells$CD3, (cells$cell_no + 10000 * (cells$file_no - 1)) / 10,
               tolerance = 1e-4)
  m <- read_all(res$files)[[1]]
  expect_equal(cells$CD3, as.vector(m[, "CD3"]), tolerance = 1e-6)
})

test_that("the analyses of the input are dropped, and the cells saved", {
  x <- fb_four()
  x$fb@exprs <- data.frame(
    "FSC-A" = 1:3, CD3 = 1:3, file_no = 1L, cell_no = 1:3, check.names = FALSE
  )
  x$fb <- fb_add_reduction(x$fb, cbind(1:3, 3:1), "UMAP",
                           channels = c("u1", "u2"))
  res <- export(x, by = "all")
  expect_equal(nrow(fb_analysis(res$fb)), 0)
  expect_equal(nrow(fb_analysis_info(res$fb)), 0)
  expect_equal(nrow(res$fb@exprs), 1000)
  # written with the cells, read back the same
  dir <- file.path(dirname(x$out), "saved")
  dir.create(dir)
  fb1 <- res$fb
  fb1@storage$dirn <- dir
  suppressMessages(fb_write(fb1, write_exprs = TRUE))
  back <- suppressMessages(
    fb_open(project_dir = dir, from = "rdata", check_fcs = FALSE))
  expect_equal(back@exprs[c("file_no", "cell_no")],
               fb1@exprs[c("file_no", "cell_no")], ignore_attr = TRUE)
  expect_equal(back@exprs$CD3, fb1@exprs$CD3, tolerance = 1e-6)
})
