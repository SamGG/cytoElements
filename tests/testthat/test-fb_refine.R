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
  fb@procs$analysis <- data.frame(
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
  no_cluster@procs$analysis <- fb@procs$analysis[1:2, ]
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
  a <- fb2@procs$analysis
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
