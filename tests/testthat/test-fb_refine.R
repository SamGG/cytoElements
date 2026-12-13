# Exchange with cluster_refine: input folder, result, new clustering. Synthetic
# cells only, in temporary folders.

# a flowBunch with cells, a clustering (with an empty value) and a reduction
refine_fb <- function(n = 50) {
  fb <- flowBunch()
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "Nd142", "Nd143", "Time"),
    antigen = c("FSC-A", "CD3", "CD4", "Time"),
    transf_method = c(NA, "asinh", "asinh", NA),
    transf_params = c(NA, 5, 5, NA),
    stringsAsFactors = FALSE
  )
  set.seed(1)
  cl <- rep(c(1, 2, 5), length.out = n)
  cl[3] <- NA
  fb@exprs <- data.frame(
    "FSC-A" = runif(n, 0, 1000), Nd142 = runif(n, 0, 200),
    Nd143 = runif(n, 0, 200), Time = seq_len(n), file_no = 1L,
    cell_no = seq_len(n), cl = cl, U1 = rnorm(n), U2 = rnorm(n),
    check.names = FALSE
  )
  fb@options$transformed <- FALSE
  fb@analysis <- data.frame(
    fcs_colname = c("U1", "U2", "cl"), name = c("UMAP", "UMAP", "FlowSOM"),
    type = c("dr", "dr", "cluster"), axis = c(1L, 2L, NA),
    stringsAsFactors = FALSE
  )
  fb@label <- data.frame(
    pheno_col = c("type", "type", "lineage"), fcs_colname = "cl",
    level = c(1L, 2L, 1L), label = c("T cells", "B cells", "lymphoid"),
    stringsAsFactors = FALSE
  )
  fb
}

read_f32 <- function(path, n) {
  readBin(path, "double", n = n, size = 4, endian = "little")
}

test_that("fb_refine_export writes the markers, clusterings and reductions", {
  d <- new_dir()
  fb <- refine_fb()
  meta <- fb_refine_export(fb, d, title = "demo")
  expect_setequal(
    list.files(d),
    c("meta.json", "intensities.f32", "clustering_1.i16", "embedding_1.f32")
  )
  json <- jsonlite::read_json(file.path(d, "meta.json"))
  expect_identical(json$format, 1L)
  expect_identical(json$n_cells, 50L)
  expect_identical(json$title, "demo")
  # markers only (no scatter, no time, no analysis channel), named by antigen
  expect_identical(vapply(json$markers, `[[`, "", "name"), c("CD3", "CD4"))
  expect_identical(vapply(json$markers, `[[`, "", "channel"),
                   c("Nd142", "Nd143"))
  # transformed values, one marker after the other, in float32
  x <- read_f32(file.path(d, "intensities.f32"), 100)
  expect_equal(x[1:50], asinh(fb@exprs$Nd142 / 5), tolerance = 1e-6)
  expect_equal(x[51:100], asinh(fb@exprs$Nd143 / 5), tolerance = 1e-6)
  lims <- c(json$markers[[1]]$min, json$markers[[1]]$max)
  expect_true(lims[1] < min(x[1:50]) && lims[2] > max(x[1:50]))
  # codes: the empty value is 0; labels of the first annotation only
  cl <- json$clusterings[[1]]
  expect_identical(cl$name, "FlowSOM")
  codes <- readBin(file.path(d, cl$file), "integer", n = 50, size = 2,
                   endian = "little")
  expect_identical(codes, as.integer(ifelse(is.na(fb@exprs$cl), 0,
                                            fb@exprs$cl)))
  expect_identical(cl$labels, list("1" = "T cells", "2" = "B cells"))
  # the reduction: x values then y values
  e <- json$embeddings[[1]]
  expect_identical(e$name, "UMAP")
  expect_identical(unlist(e$axes), c("U1", "U2"))
  expect_equal(read_f32(file.path(d, e$file), 100),
               c(fb@exprs$U1, fb@exprs$U2), tolerance = 1e-6)
})

test_that("fb_refine_export uses the display limits and writes empty labels", {
  d <- new_dir()
  fb <- refine_fb()
  fb@panel$x_min <- c(NA, -1, NA, NA)
  fb@panel$x_max <- c(NA, 6, NA, NA)
  fb@label <- fb@label[0, ]
  fb_refine_export(fb, d)
  json <- jsonlite::read_json(file.path(d, "meta.json"))
  expect_identical(c(json$markers[[1]]$min, json$markers[[1]]$max), c(-1L, 6L))
  expect_false(identical(json$markers[[2]]$min, -1L))
  expect_match(paste(readLines(file.path(d, "meta.json")), collapse = ""),
               '"labels": \\{\\}')
})

test_that("fb_refine_export refuses what cluster_refine cannot use", {
  d <- new_dir()
  fb <- refine_fb()
  no_cells <- fb
  no_cells@exprs <- fb@exprs[0, ]
  expect_error(fb_refine_export(no_cells, d), "no cells")
  no_cluster <- fb
  no_cluster@analysis <- fb_analysis(fb)[1:2, ]
  expect_error(fb_refine_export(no_cluster, d), "no clustering")
  missing <- fb
  missing@exprs$Nd142[4] <- NA
  expect_error(fb_refine_export(missing, d), "Nd142")
  too_big <- fb
  too_big@exprs$cl[1] <- 40000
  expect_error(fb_refine_export(too_big, d), "between 0 and 32767")
})

write_result <- function(d, codes, status = "applied") {
  writeBin(as.integer(codes), file.path(d, "result.i16"), size = 2,
           endian = "little")
  doc <- list(format = 1, status = status, codes_file = "result.i16",
              n_cells = length(codes), source = "FlowSOM",
              labels = list("1" = "T cells", "7" = "new"),
              history = list("merged 1+2", "new cluster 7"),
              settings = list(markers = list("CD3")))
  jsonlite::write_json(doc, file.path(d, "result.json"), auto_unbox = TRUE)
  file.path(d, "result.json")
}

# colours and tree as cluster_refine >= 0.3.0 writes them (rows of objects)
refine_extras <- list(
  colours = list("0" = "#969696", "1" = "#f20c0c", "7" = "#1a8cd9"),
  tree = list(
    markers = list("CD3", "CD4"), scaling = "median / IQR_marker (q25-q75)",
    nodes = list(
      list(code = 1, n_cells = 2, x = -0.5, y = 0.25, colour = "#f20c0c"),
      list(code = 7, n_cells = 2, x = 0.5, y = -0.25, colour = "#1a8cd9")),
    edges = list(list(from = 1, to = 7, length = 2.5))
  )
)

test_that("fb_refine_result reads the colours and the tree when given", {
  d <- new_dir()
  codes <- c(0L, 1L, 7L, 7L, 1L)
  r <- fb_refine_result(write_result(d, codes))
  expect_null(r$colours)
  expect_null(r$tree)
  f <- file.path(d, "result.json")
  doc <- jsonlite::read_json(f)
  jsonlite::write_json(c(doc, refine_extras), f, auto_unbox = TRUE)
  r <- fb_refine_result(f)
  expect_identical(r$colours,
                   c("0" = "#969696", "1" = "#f20c0c", "7" = "#1a8cd9"))
  expect_identical(r$tree$markers, c("CD3", "CD4"))
  expect_identical(r$tree$nodes, data.frame(
    code = c(1L, 7L), n_cells = c(2, 2), x = c(-0.5, 0.5), y = c(0.25, -0.25)))
  expect_identical(r$tree$edges, data.frame(from = 1L, to = 7L, length = 2.5))
  # no marker in use: positions null, no edge
  extras <- refine_extras
  extras$tree$nodes <- lapply(extras$tree$nodes, function(n) {
    n$x <- NULL; n$y <- NULL; n
  })
  extras$tree$edges <- list()
  jsonlite::write_json(c(doc, extras), f, auto_unbox = TRUE)
  r <- fb_refine_result(f)
  expect_true(all(is.na(r$tree$nodes$x)))
  expect_identical(nrow(r$tree$edges), 0L)
})

test_that("the colours and the tree of a clustering are kept with it", {
  dir <- new_dir()
  fb <- make_fb(dir)
  fb@exprs <- data.frame(CD3 = rnorm(6), file_no = 1L, cell_no = 1:6)
  codes <- c(0L, 1L, 7L, 7L, 1L, 1L)
  d <- new_dir()
  f <- write_result(d, codes)
  doc <- jsonlite::read_json(f)
  jsonlite::write_json(c(doc, refine_extras), f, auto_unbox = TRUE)
  r <- fb_refine_result(f)
  fb2 <- fb_add_clustering(fb, r$codes, "refined", labels = r$labels,
                           params = list(note = "kept"),
                           colours = r$colours, tree = r$tree)
  expect_identical(fb_cluster_colours(fb2, "refined"), r$colours)
  fb_write(fb2, write_exprs = TRUE)
  back <- suppressMessages(
    fb_open(project_dir = dir, from = "rdata", check_fcs = FALSE))
  expect_identical(fb_cluster_colours(back, "refined"), r$colours)
  tree <- fb_cluster_tree(back, "refined")
  expect_identical(tree$markers, c("CD3", "CD4"))
  expect_identical(tree$nodes$code, c(1L, 7L))
  expect_identical(tree$nodes$colour, c("#f20c0c", "#1a8cd9"))
  expect_equal(tree$nodes$x, c(-0.5, 0.5))
  expect_identical(tree$edges, r$tree$edges)
  params <- jsonlite::fromJSON(fb_analysis_info(back, "refined")$params)
  expect_identical(params$note, "kept")
  # a clustering without them
  fb3 <- fb_add_clustering(fb, codes, "plain")
  expect_null(fb_cluster_colours(fb3, "plain"))
  expect_null(fb_cluster_tree(fb3, "plain"))
  expect_error(fb_cluster_tree(fb3, "nope"), "No analysis")
  expect_error(fb_add_clustering(fb, codes, "x", colours = c("1" = "red")),
               "pattern")
})

test_that("a text too long for an Excel cell is cut in the xlsx only", {
  df <- data.frame(name = "a", params = strrep("x", 40000))
  out <- .xlsx_cell_texts(df)
  expect_identical(nchar(out$params), 32767L)
  expect_match(out$params, "whole text is in the json")
  expect_identical(out$name, "a")
})

test_that("fb_refine_result reads an applied or a cancelled result", {
  d <- new_dir()
  codes <- c(0L, 1L, 7L, 7L, 32767L)
  r <- fb_refine_result(write_result(d, codes))
  expect_identical(r$status, "applied")
  expect_identical(r$codes, codes)
  expect_identical(r$source, "FlowSOM")
  expect_identical(r$labels, c("1" = "T cells", "7" = "new"))
  expect_identical(r$history, c("merged 1+2", "new cluster 7"))
  jsonlite::write_json(list(format = 1, status = "cancelled"),
                       file.path(d, "c.json"), auto_unbox = TRUE)
  expect_identical(fb_refine_result(file.path(d, "c.json")),
                   list(status = "cancelled"))
  writeBin(1:2, file.path(d, "result.i16"), size = 2, endian = "little")
  expect_error(fb_refine_result(file.path(d, "result.json")), "incomplete")
})

test_that("fb_add_clustering adds a channel, an analysis and labels", {
  fb <- refine_fb()
  codes <- rep(c(0L, 1L, 7L), length.out = 50)
  fb2 <- fb_add_clustering(fb, codes, "FlowSOM refined",
                           labels = c("1" = "T cells"))
  expect_identical(fb2@exprs[["FlowSOM refined"]], codes)
  a <- fb_analysis(fb2)
  expect_identical(a[4, "name"], "FlowSOM refined")
  expect_identical(a[4, "type"], "cluster")
  lab <- fb2@label[fb2@label$fcs_colname == "FlowSOM refined", ]
  expect_identical(lab$level, c(0L, 1L, 7L))
  expect_identical(lab$label, c("unassigned", "T cells", "7"))
  expect_identical(nrow(fb2@label), nrow(fb@label) + 3L)
  expect_error(fb_add_clustering(fb2, codes, "FlowSOM refined"), "already")
  expect_error(fb_add_clustering(fb, codes[-1], "x"), "length")
  expect_error(fb_add_clustering(fb, codes, "x", channel = "cl"), "already")
  # a name that is a channel already gets another channel
  fb3 <- fb_add_clustering(fb, codes, "cl")
  expect_identical(tail(colnames(fb3@exprs), 1), "cl_1")
  # the result is exported again like any clustering
  d <- new_dir()
  meta <- fb_refine_export(fb2, d)
  expect_identical(vapply(meta$clusterings, `[[`, "", "name"),
                   c("FlowSOM", "FlowSOM refined"))
})
