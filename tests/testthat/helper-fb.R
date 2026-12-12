# Helpers shared by the test files of the storage of a flowBunch. Only
# synthetic objects and empty placeholder files in temporary folders.

# a new empty temporary folder, removed at the end of the calling test
new_dir <- function(env = parent.frame()) {
  d <- tempfile("fb")
  dir.create(d)
  withr::defer(unlink(d, recursive = TRUE), envir = env)
  d
}

npath <- function(x) normalizePath(x, winslash = "/", mustWork = FALSE)

# a flowBunch with a two-channel panel and transformations
make_fb <- function(dir, name = "demo", files = c("a.fcs", "b.fcs")) {
  fb <- flowBunch()
  fb@pheno <- data.frame(
    file_name = files, sample_id = sub("\\.fcs$", "", basename(files)),
    TOT = seq(10L, by = 10L, length.out = length(files)),
    stringsAsFactors = FALSE
  )
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "CD3"), antigen = c("FSC-A", "CD3"),
    guess_antigen = NA, comment = "", stringsAsFactors = FALSE
  )
  fb@storage$basen <- name
  fb@storage$dirn <- dir
  suppressMessages(fb_tr_set_params(fb, "asinh", 5))
}

# a flowBunch whose folder is `dir`, reading FCS files from `input`
fb_for <- function(dir, input, files) {
  fb <- flowBunch()
  fb@pheno <- data.frame(
    file_name = files, sample_id = sub("\\.fcs$", "", basename(files)),
    TOT = 10L, stringsAsFactors = FALSE
  )
  fb@panel <- data.frame(
    fcs_colname = "CD3", antigen = "CD3", transf_method = "asinh",
    transf_params = 5, stringsAsFactors = FALSE
  )
  fb@storage$basen <- "demo"
  fb@storage$dirn <- dir
  fb@input$dirn <- input
  fb
}

# a flowBunch with a clustering (two annotations) and a dimension reduction
with_analysis <- function(fb) {
  fb@label <- data.frame(
    pheno_col = c("cell type", "cell type", "lineage", "lineage"),
    fcs_colname = "FlowSOM", level = c(1L, 2L, 1L, 2L),
    label = c("T cells", "B cells", "lymphoid", "lymphoid"),
    stringsAsFactors = FALSE
  )
  fb@analysis <- .analysis_normalize(data.frame(
    fcs_colname = c("UMAP_1", "UMAP_2", "FlowSOM"),
    name = c("UMAP", "UMAP", "FlowSOM"),
    type = c("dr", "dr", "cluster"), axis = c(1L, 2L, NA),
    stringsAsFactors = FALSE
  ))
  fb@analysis_info <- fb_analysis_info(fb)       # a row of NA per analysis
  fb
}
