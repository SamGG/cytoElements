# Import of the results of an analysis. Synthetic files in temporary folders.

# two FCS files, exported all together, then "analyzed": shuffled, with a
# dimension reduction and a clustering added
make_analysis <- function(dir, keep = NULL, edit = identity) {
  fb <- fb_two_files(dir)
  fb@pheno$n_draw <- c(30L, 20L)
  fb@pheno$condition <- c("ctrl", "trt")
  fb@storage$basen <- "demo"
  res <- fb_export_fcs(
    fb, "n_draw", file.path(dir, "out"), by = "all", annotate = "condition",
    seed = 3, verbose = 0
  )
  m <- flowCore::exprs(flowCore::read.FCS(
    res$files, transformation = FALSE, truncate_max_range = FALSE))
  m <- cbind(m, UMAP_1 = m[, "CD3"] / 1000, UMAP_2 = m[, "cell_no"] / 100,
             leiden = as.numeric(m[, "CD3"] %% 3) + 1)
  set.seed(1)
  m <- m[sample(nrow(m)), ]
  if (!is.null(keep)) m <- m[keep, ]
  m <- edit(m)
  path <- file.path(dir, "analyzed.fcs")
  # the ranges of the file are those of the finite values
  finite <- m
  finite[!is.finite(finite)] <- 0
  ff <- flowCore::flowFrame(finite)
  flowCore::exprs(ff) <- m
  flowCore::write.FCS(ff, path)
  list(fb = res$fb, export = res$files, analyzed = path)
}

run_import <- function(a, ...) {
  fb_import_analysis(
    a$fb, a$analyzed, a$export, dr = list(UMAP = c("UMAP_1", "UMAP_2")),
    clusters = c(Leiden = "leiden"), verbose = 0, ...
  )
}

new_dir <- function(env = parent.frame()) {
  d <- tempfile("imp")
  dir.create(d)
  withr::defer(unlink(d, recursive = TRUE), envir = env)
  d
}


test_that("cells are matched by file_no and cell_no, whatever their order", {
  a <- make_analysis(new_dir())
  r <- run_import(a)
  x <- r$fb@exprs
  expect_equal(nrow(x), 50)
  expect_equal(r$n_unmatched, 0)
  expect_equal(x$UMAP_1, x$CD3 / 1000, tolerance = 1e-6)
  expect_equal(x$UMAP_2, x$cell_no / 100, tolerance = 1e-6)
  expect_equal(x$leiden, as.integer(x$CD3 %% 3) + 1L)
  # the order of the export: by file, then the cells drawn
  expect_equal(x$file_no, rep(1:2, c(30, 20)))
  expect_false(anyDuplicated(colnames(x)) > 0)
  expect_equal(r$analysis$type, c("dr", "dr", "cluster"))
  expect_equal(r$fb@procs$analysis, r$analysis)
  expect_equal(r$fb@panel, a$fb@panel)
  expect_equal(r$dictionary$label[r$dictionary$fcs_colname == "leiden"],
               c("1", "2", "3"))
  expect_true("condition_no" %in% r$dictionary$fcs_colname)
})


test_that("the exported cells absent from the analyzed file are counted", {
  a <- make_analysis(new_dir(), keep = 1:35)
  r <- run_import(a)
  expect_equal(r$n_unmatched, 15)
  expect_equal(nrow(r$fb@exprs), 35)
  expect_equal(r$counts$exported, c(30L, 20L))
  expect_equal(sum(r$counts$matched), 35)
  expect_equal(r$counts$exported - r$counts$matched, r$counts$unmatched)
  expect_equal(r$counts$sample_id, c("sa", "sb"))
})


test_that("the labels of the clusters go in the dictionary", {
  d <- new_dir()
  a <- make_analysis(d)
  lab <- data.frame(fcs_colname = "leiden", level = 1:2, label = c("T", "B"))
  expect_warning(r <- run_import(a, labels = lab), "without a label")
  got <- r$dictionary[r$dictionary$fcs_colname == "leiden", ]
  expect_equal(got$label, c("T", "B", "3"))
  # written for Astrolabe, then read back, and from the dictionary
  files <- fb_astrolabe_export(r$fb, file.path(d, "astrolabe"), "leiden")
  expect_equal(fb_read_labels(file.path(d, "astrolabe"))$label, got$label)
  expect_equal(fb_read_labels(files)$fcs_colname, rep("leiden", 3))
  utils::write.csv(r$dictionary, file.path(d, "dictionary.csv"),
                   row.names = FALSE)
  back <- fb_read_labels(file.path(d, "dictionary.csv"))
  expect_equal(back$label[back$fcs_colname == "leiden"], got$label)
})


test_that("a clustering may have several annotations", {
  d <- new_dir()
  a <- make_analysis(d)
  f <- file.path(d, "l.csv")
  writeLines(c("pheno_col,fcs_colname,level,label",
               "celltype,leiden,1,T", "celltype,leiden,2,B",
               "celltype,leiden,3,NK", "lineage,leiden,1,lymphoid",
               "lineage,leiden,2,lymphoid"), f)
  lab <- fb_read_labels(f)
  expect_equal(unique(lab$pheno_col), c("celltype", "lineage"))
  expect_warning(r <- run_import(a, labels = lab), "annotation 'lineage'")
  got <- r$dictionary[r$dictionary$fcs_colname == "leiden", ]
  expect_equal(got$pheno_col, rep(c("celltype", "lineage"), each = 3))
  expect_equal(got$level, rep(1:3, 2))
  expect_equal(got$label, c("T", "B", "NK", "lymphoid", "lymphoid", "3"))
  # the first annotation as <channel>.csv, the others in a folder of their name
  files <- fb_astrolabe_export(r$fb, file.path(d, "astrolabe"), "leiden")
  expect_equal(files, file.path(d, "astrolabe",
                                c("leiden.csv", "lineage/leiden.csv")))
  expect_equal(fb_read_labels(files[2])$label, c("lymphoid", "lymphoid", "3"))
  # the dictionary written is read back, with its annotations
  utils::write.csv(r$dictionary, file.path(d, "dictionary.csv"),
                   row.names = FALSE)
  back <- fb_read_labels(file.path(d, "dictionary.csv"))
  expect_equal(back[back$fcs_colname == "leiden", ], got, ignore_attr = TRUE)
})


test_that("label files: separators, BOM, wrong content", {
  d <- new_dir()
  f <- file.path(d, "l.csv")
  writeLines(c("\ufefffcs_colname;level;label", "k;0;NA", "k;1;T cells"), f,
             useBytes = TRUE)
  expect_equal(fb_read_labels(f)$label, c("NA", "T cells"))
  writeLines(c("fcs_colname,level,label", "k,1,a", "k,1,b"), f)
  expect_error(fb_read_labels(f), "two labels")
  writeLines(c("fcs_colname,level,label", "k,x,a"), f)
  expect_error(fb_read_labels(f), "whole numbers")
  writeLines(c("a,b", "1,2"), f)
  expect_error(fb_read_labels(f), "needs the columns")
  expect_error(fb_read_labels(new_dir()), "No CSV file")
})


test_that("empty clusters are coded 0, empty coordinates are kept", {
  a <- make_analysis(new_dir(), edit = function(m) {
    m[1, "leiden"] <- NaN
    m[2, "UMAP_1"] <- NaN
    m
  })
  w <- testthat::capture_warnings(r <- run_import(a))
  expect_true(any(grepl("without cluster", w)))
  expect_true(any(grepl("empty coordinate", w)))
  expect_equal(sum(r$fb@exprs$leiden == 0), 1)
  expect_equal(sum(is.na(r$fb@exprs$UMAP_1)), 1)
  got <- r$dictionary[r$dictionary$fcs_colname == "leiden", ]
  expect_equal(got$label[got$level == 0], "NA")
})


test_that("what cannot be matched is refused", {
  edits <- list(
    "appear twice" = function(m) rbind(m, m[1, ]),
    "1 of the 50 cells" = function(m) { m[1, "cell_no"] <- 999999; m },
    "whole numbers written" = function(m) { m[1, "cell_no"] <- 1.5; m },
    "must hold whole numbers" = function(m) { m[1, "leiden"] <- 1.5; m },
    "no channel 'file_no'" = function(m) m[, colnames(m) != "file_no"]
  )
  for (message in names(edits)) {
    a <- make_analysis(new_dir(), edit = edits[[message]])
    expect_error(run_import(a), message)
  }
  a <- make_analysis(new_dir())
  expect_error(
    fb_import_analysis(a$fb, a$analyzed, a$export, clusters = "nothing"),
    "not in the analyzed file")
  expect_error(
    fb_import_analysis(a$fb, a$analyzed, a$export, clusters = "CD3",
                       verbose = 0),
    "already in the export")
  expect_error(fb_import_analysis(a$fb, a$analyzed, a$export), "at least one")
  expect_error(
    fb_import_analysis(a$fb, a$analyzed, a$export,
                       dr = list(U = "UMAP_1")), "two channels")
})


test_that("renamed key channels, and rewritten marker values", {
  a <- make_analysis(new_dir(), edit = function(m) {
    colnames(m)[colnames(m) == "cell_no"] <- "event"
    m[, "CD3"] <- asinh(m[, "CD3"] / 5)
    m
  })
  expect_warning(r <- run_import(a, cell_no_channel = "event"), "other values")
  expect_equal(r$changed, "CD3")
  expect_true(max(r$fb@exprs$CD3) > 100)        # the exported values are kept
})


test_that("the cells and the analysis survive writing and opening", {
  d <- new_dir()
  r <- run_import(make_analysis(d))
  fb <- r$fb
  fb@storage$dirn <- d
  suppressMessages(fb_write(fb, write_exprs = TRUE))
  back <- suppressMessages(
    fb_open(project_dir = d, from = "rdata", check_fcs = FALSE))
  # every column reads back, the code of the condition (condition_no) too;
  # the channels are saved in float32
  expect_equal(colnames(back@exprs), colnames(fb@exprs))
  expect_equal(back@exprs, fb@exprs, tolerance = 1e-6)
  expect_identical(back@exprs$condition_no, fb@exprs$condition_no)
  expect_identical(back@exprs$cell_no, fb@exprs$cell_no)
  expect_equal(back@procs$analysis, r$analysis)
  issues <- fb_check_consistency(back)
  expect_false(any(grepl("Channels of the cells", unlist(issues))))
})
