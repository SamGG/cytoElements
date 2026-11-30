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
               c("demo_batch_b1.fcs", "demo_batch_b2.fcs"))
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

  empty <- fb_four()
  empty$fb@pheno$condition[3] <- ""
  expect_error(export(empty, by = "all"), "empty for file\\(s\\) to export")
  empty$fb@pheno$plan[3] <- 0L                             # not exported: no problem
  expect_silent(export(empty, by = "all"))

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
