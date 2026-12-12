# Split of cells into FCS files (R/fb_split.R). Synthetic cells and tiny FCS
# files in temporary folders.

# three files of 5, 4 and 6 cells; the clustering FlowSOM has the clusters 1 to
# 3 (none of 3 in the file 2) and two annotations; UMAP is a reduction
split_fb <- function(dir = new_dir(env), env = parent.frame()) {
  fb <- flowBunch()
  fb@pheno <- data.frame(
    file_no = 1:3, file_name = c("a.fcs", "b.fcs", "c.fcs"),
    sample_id = c("sA", "sB", "sC"), stringsAsFactors = FALSE
  )
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "B1-A"), antigen = c("FSC-A", "CD3"),
    stringsAsFactors = FALSE
  )
  n <- c(5, 4, 6)
  cluster <- c(1, 1, 2, 3, 3,  1, 2, 2, 2,  3, 3, 3, 3, 1, 2)
  fb@exprs <- data.frame(
    `FSC-A` = seq_len(sum(n)) * 10, `B1-A` = seq_len(sum(n)) / 2,
    file_no = rep(1:3, n), cell_no = unlist(lapply(n, seq_len)),
    UMAP_1 = seq_len(sum(n)) / 100, UMAP_2 = -seq_len(sum(n)) / 100,
    FlowSOM = cluster, check.names = FALSE
  )
  fb@label <- data.frame(
    pheno_col = rep(c("cell type", "lineage"), each = 3),
    fcs_colname = "FlowSOM", level = rep(1:3, 2),
    label = c("T cells", "B cells", "Monocytes", "lymphoid", "lymphoid",
              "myeloid"),
    stringsAsFactors = FALSE
  )
  fb@analysis <- .analysis_normalize(data.frame(
    fcs_colname = c("UMAP_1", "UMAP_2", "FlowSOM"),
    name = c("UMAP", "UMAP", "FlowSOM"), type = c("dr", "dr", "cluster"),
    axis = c(1L, 2L, NA), stringsAsFactors = FALSE
  ))
  fb@storage$basen <- "demo"
  fb@storage$dirn <- dir
  fb
}

split_it <- function(fb, ..., outdir = new_dir(parent.frame())) {
  res <- suppressMessages(fb_split_fcs(fb, outdir, verbose = 0, ...))
  res$dir <- outdir
  res
}

read_out <- function(res, file) {
  flowCore::exprs(flowCore::read.FCS(
    file.path(res$dir, file), transformation = FALSE,
    truncate_max_range = FALSE))
}

fcs_names <- function(res) sort(basename(res$files))

# ---- by file ----------------------------------------------------------------

test_that("splitting by file gives one file per file, with every channel", {
  fb <- split_fb()
  res <- split_it(fb, by = "file", annotation = NULL)
  expect_equal(fcs_names(res), c("a.fcs", "b.fcs", "c.fcs"))
  expect_equal(res$manifest$cells, c(5, 4, 6))
  expect_equal(res$manifest$file_no, 1:3)
  b <- read_out(res, "b.fcs")
  expect_equal(nrow(b), 4)
  expect_equal(
    unname(colnames(b)),
    c("FSC-A", "B1-A", "file_no", "cell_no", "UMAP_1", "UMAP_2", "FlowSOM"))
  expect_equal(unname(b[, "FSC-A"]), fb@exprs$`FSC-A`[6:9], tolerance = 1e-6)
  expect_equal(unname(b[, "cell_no"]), 1:4)
  expect_true(all(b[, "file_no"] == 2))
  desc <- flowCore::parameters(flowCore::read.FCS(
    file.path(res$dir, "a.fcs")))@data$desc
  expect_equal(as.character(desc[1:2]), c("FSC-A", "CD3"))   # the antigen of the panel
})

test_that("a pheno column names the files", {
  res <- split_it(split_fb(), by = "file", file_name_col = "sample_id")
  expect_equal(fcs_names(res), c("sA.fcs", "sB.fcs", "sC.fcs"))
  fb <- split_fb()
  fb@pheno$sample_id <- c("x", "x", "y")
  expect_error(split_it(fb, by = "file", file_name_col = "sample_id"),
               "same name")
  fb@pheno$sample_id[2] <- NA
  expect_error(split_it(fb, by = "file", file_name_col = "sample_id"),
               "empty name")
})

# ---- by cluster ---------------------------------------------------------------

test_that("splitting by cluster pools the files, one file per cluster", {
  fb <- split_fb()
  res <- split_it(fb, by = "cluster", annotation = "cell type")
  expect_equal(fcs_names(res),
               c("demo_B_cells.fcs", "demo_Monocytes.fcs", "demo_T_cells.fcs"))
  expect_equal(res$manifest$cells[match("demo_T_cells.fcs", res$manifest$output)], 4)
  t_cells <- read_out(res, "demo_T_cells.fcs")
  expect_equal(unname(t_cells[, "file_no"]), c(1, 1, 2, 3))
  expect_true(all(t_cells[, "FlowSOM"] == 1))
  expect_equal(sum(res$manifest$cells), 15)
  expect_equal(res$groups$cells, c(4, 5, 6))
})

test_that("a cluster alone is named by its name, its number or both", {
  fb <- split_fb()
  by_id <- split_it(fb, by = "cluster", annotation = "cell type", name_by = "id")
  expect_equal(fcs_names(by_id), c("demo_1.fcs", "demo_2.fcs", "demo_3.fcs"))
  both <- split_it(fb, by = "cluster", annotation = "cell type",
                   name_by = "id_name")
  expect_equal(fcs_names(both),
               c("demo_1_T_cells.fcs", "demo_2_B_cells.fcs",
                 "demo_3_Monocytes.fcs"))
})

test_that("the annotation is required when there are several, and must exist", {
  fb <- split_fb()
  expect_error(split_it(fb, by = "cluster"), "several annotations.*choose")
  expect_error(split_it(fb, by = "cluster", annotation = "nope"),
               "no annotation 'nope'.*cell type, lineage")
  one <- split_fb()
  one@label <- one@label[one@label$pheno_col == "cell type", ]
  expect_equal(
    fcs_names(split_it(one, by = "cluster")),
    c("demo_B_cells.fcs", "demo_Monocytes.fcs", "demo_T_cells.fcs"))
})

test_that("clusters with the same name stop the split and say what to do", {
  expect_error(
    split_it(split_fb(), by = "cluster", annotation = "lineage"),
    "same name.*lymphoid.*id_name")
  res <- split_it(split_fb(), by = "cluster", annotation = "lineage",
                  name_by = "id_name")
  expect_length(res$files, 3)
})

test_that("an unnamed cluster takes its number, an empty value is 0, named NA", {
  fb <- split_fb()
  fb@label <- fb@label[0, ]
  fb@exprs$FlowSOM[2] <- NA
  res <- suppressWarnings(split_it(fb, by = "cluster"))
  expect_equal(fcs_names(res),
               c("demo_1.fcs", "demo_2.fcs", "demo_3.fcs", "demo_NA.fcs"))
  expect_equal(res$manifest$cells[res$manifest$output == "demo_NA.fcs"], 1)
  expect_equal(res$manifest$clusters[res$manifest$output == "demo_NA.fcs"], "0")
  zero <- read_out(res, "demo_NA.fcs")
  expect_equal(unname(zero[, "FlowSOM"]), 0)
  by_id <- suppressWarnings(split_it(fb, by = "cluster", name_by = "id"))
  expect_true("demo_0.fcs" %in% basename(by_id$files))
})

# ---- by file and cluster -----------------------------------------------------

test_that("splitting by file and cluster skips the empty combinations", {
  fb <- split_fb()
  res <- split_it(fb, by = "file_cluster", annotation = "cell type")
  expect_equal(nrow(res$manifest), 8)
  expect_false("b_Monocytes.fcs" %in% basename(res$files))
  expect_true("c_Monocytes.fcs" %in% basename(res$files))
  expect_equal(sum(res$manifest$cells), 15)
  expect_equal(nrow(res$counts), 9)            # 3 files x 3 clusters, zeros kept
  expect_equal(
    res$counts$cells[res$counts$file == "b" & res$counts$group == "Monocytes"], 0)
  one <- read_out(res, "a_T_cells.fcs")
  expect_equal(unname(one[, "cell_no"]), 1:2)
})

# ---- groups -------------------------------------------------------------------

test_that("groups merge clusters, the others make the remaining group", {
  fb <- split_fb()
  groups <- list(list(suffix = "lympho", clusters = c(1, 2)))
  res <- split_it(fb, by = "cluster", annotation = "cell type", groups = groups)
  expect_equal(fcs_names(res), c("demo_lympho.fcs", "demo_other.fcs"))
  expect_equal(sum(res$manifest$cells), 15)
  lympho <- read_out(res, "demo_lympho.fcs")
  expect_setequal(unique(lympho[, "FlowSOM"]), c(1, 2))
  expect_equal(res$groups$clusters, c("1,2", "3"))
  res <- split_it(fb, by = "cluster", annotation = "cell type",
                  groups = groups, remaining = "rest")
  expect_equal(fcs_names(res), c("demo_lympho.fcs", "demo_rest.fcs"))
})

test_that("several groups, and the remaining group by file", {
  fb <- split_fb()
  groups <- list(list(suffix = "T", clusters = 1), list(suffix = "BM", clusters = c(2, 3)))
  res <- split_it(fb, by = "file_cluster", annotation = "cell type",
                  groups = groups)
  expect_false("c_other.fcs" %in% basename(res$files))   # no cluster left
  expect_true(all(c("a_T.fcs", "a_BM.fcs", "c_BM.fcs") %in% basename(res$files)))
  expect_equal(sum(res$manifest$cells), 15)
})

test_that("clusters in no group are left out with remaining = NULL", {
  groups <- list(list(suffix = "T", clusters = 1))
  expect_warning(
    res <- split_it(split_fb(), by = "cluster", annotation = "cell type",
                    groups = groups, remaining = NULL),
    "left out")
  expect_equal(fcs_names(res), "demo_T.fcs")
})

test_that("groups come as the data.frame that jsonlite makes", {
  json <- '[{"suffix":"T","clusters":[1]},{"suffix":"BM","clusters":[2,3]}]'
  groups <- jsonlite::fromJSON(json, simplifyVector = TRUE)
  expect_s3_class(groups, "data.frame")
  res <- split_it(split_fb(), by = "cluster", annotation = "cell type",
                  groups = groups)
  expect_equal(fcs_names(res), c("demo_BM.fcs", "demo_T.fcs"))
})

test_that("bad groups are refused before anything is written", {
  fb <- split_fb()
  expect_error(
    split_it(fb, by = "cluster", annotation = "cell type",
             groups = list(list(suffix = "a", clusters = 1),
                           list(suffix = "b", clusters = c(1, 2)))),
    "several groups")
  expect_error(
    split_it(fb, by = "cluster", annotation = "cell type",
             groups = list(list(suffix = "a", clusters = 1),
                           list(suffix = "A", clusters = 2))),
    "same name")
  expect_error(
    split_it(fb, by = "cluster", annotation = "cell type",
             groups = list(list(suffix = "other", clusters = 1)),
             remaining = "Other"),
    "same name")
  expect_error(
    split_it(fb, by = "cluster", annotation = "cell type",
             groups = list(list(suffix = " ", clusters = 1))),
    "suffix is required")
  expect_error(
    split_it(fb, by = "cluster", annotation = "cell type",
             groups = list(list(suffix = "a", clusters = "x"))),
    "whole numbers")
  expect_error(
    split_it(fb, by = "file", groups = list(list(suffix = "a", clusters = 1))),
    "split by cluster")
  out <- new_dir()
  try(suppressMessages(fb_split_fcs(
    fb, out, by = "cluster", annotation = "cell type",
    groups = list(list(suffix = "a", clusters = 1),
                  list(suffix = "b", clusters = 1)))), silent = TRUE)
  expect_length(list.files(out), 0)
})

test_that("a group with a cluster that holds no cell warns", {
  expect_warning(
    res <- split_it(split_fb(), by = "cluster", annotation = "cell type",
                    groups = list(list(suffix = "x", clusters = c(1, 9)))),
    "hold no cell")
  expect_true("demo_x.fcs" %in% basename(res$files))
})

# ---- channels -------------------------------------------------------------------

test_that("only the channels asked for are written, with the technical ones", {
  fb <- split_fb()
  res <- split_it(fb, by = "cluster", annotation = "cell type",
                  fcs_colnames = "B1-A", keep_analysis = FALSE)
  one <- read_out(res, "demo_T_cells.fcs")
  expect_equal(unname(colnames(one)), c("B1-A", "file_no", "cell_no", "FlowSOM"))
  res <- split_it(fb, by = "file", fcs_colnames = "B1-A", keep_analysis = FALSE)
  expect_equal(unname(colnames(read_out(res, "a.fcs"))),
               c("B1-A", "file_no", "cell_no"))
  res <- split_it(fb, by = "file", fcs_colnames = "B1-A", keep_analysis = TRUE)
  expect_equal(
    unname(colnames(read_out(res, "a.fcs"))),
    c("B1-A", "file_no", "cell_no", "UMAP_1", "UMAP_2", "FlowSOM"))
  expect_error(split_it(fb, by = "file", fcs_colnames = "nope"), "nope")
})

test_that("empty coordinates stop the split unless the channel is left out", {
  fb <- split_fb()
  fb@exprs$UMAP_1[3] <- NA
  expect_error(split_it(fb, by = "file"), "Empty value.*UMAP_1")
  res <- split_it(fb, by = "file", keep_analysis = FALSE)
  expect_equal(unname(colnames(read_out(res, "a.fcs"))),
               c("FSC-A", "B1-A", "file_no", "cell_no"))
})

# ---- cells in an FCS file -----------------------------------------------------

test_that("cells can come from one FCS file, with its header", {
  fb <- split_fb()
  cells <- fb@exprs
  fb@exprs <- NULL                       # the flowBunch holds no cells
  src <- file.path(new_dir(), "all.fcs")
  ff <- flowCore::flowFrame(as.matrix(cells))
  ff@parameters@data$desc <- c("FSC-A", "CD3", rep(NA, 5))
  flowCore::write.FCS(ff, src)
  res <- split_it(fb, by = "file_cluster", fcs_file = src,
                  annotation = "cell type", fcs_colnames = c("FSC-A", "B1-A"),
                  keep_analysis = FALSE)
  expect_equal(nrow(res$manifest), 8)
  one <- flowCore::read.FCS(file.path(res$dir, "c_Monocytes.fcs"),
                            transformation = FALSE)
  expect_equal(unname(colnames(one)),
               c("FSC-A", "B1-A", "file_no", "cell_no", "FlowSOM"))
  expect_equal(unname(flowCore::exprs(one)[, "cell_no"]), 1:4)
  expect_equal(as.character(flowCore::parameters(one)@data$desc[1:2]),
               c("FSC-A", "CD3"))
  expect_equal(flowCore::keyword(one)[["CYTOELEMENTS_SPLIT_GROUP"]], "Monocytes")
  expect_error(split_it(split_fb(), by = "file", fcs_file = file.path(new_dir(), "no.fcs")),
               "does not exist|File does not exist")
})

# ---- checks ---------------------------------------------------------------------

test_that("cells and channels are checked", {
  fb <- split_fb()
  no_cells <- fb
  no_cells@exprs <- NULL
  expect_error(split_it(no_cells, by = "file"), "holds no cells")
  expect_error(split_it(fb, by = "cluster", annotation = "cell type",
                        cluster_channel = "nope"), "'nope' not found")
  expect_error(split_it(fb, by = "cluster", annotation = "cell type",
                        cluster_channel = "file_no"), "must differ|whole numbers")
  lost <- fb
  lost@exprs$file_no[1] <- 9
  expect_error(split_it(lost, by = "file"), "not in pheno")
  frac <- fb
  frac@exprs$FlowSOM[1] <- 1.5
  expect_error(split_it(frac, by = "cluster", annotation = "cell type"),
               "whole numbers")
  expect_error(split_it(fb, by = "file", file_channel = "nope"), "no channel")
  two <- fb
  two@analysis <- rbind(fb_analysis(two), .analysis_normalize(data.frame(
    fcs_colname = "Other", name = "Other", type = "cluster", axis = NA)))
  expect_error(split_it(two, by = "cluster", annotation = "cell type"),
               "Give the clustering channel.*FlowSOM, Other")
})

test_that("existing files stop the split unless overwrite", {
  fb <- split_fb()
  first <- split_it(fb, by = "file")
  expect_error(suppressMessages(fb_split_fcs(fb, first$dir, by = "file")),
               "exist")
  expect_length(suppressMessages(
    fb_split_fcs(fb, first$dir, by = "file", overwrite = TRUE, verbose = 0)$files), 3)
})
