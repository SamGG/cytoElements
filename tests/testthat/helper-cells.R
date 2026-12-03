# A synthetic flowBunch with cells loaded, shared by the tests of the
# conversions (fb_as_sce, fb_as_fcd): 3 files (4, 3 and 5 cells), a scatter
# channel and three markers. The raw intensities are kept in attr(, "raw").
sce_fb <- function(transformed = FALSE, extra_panel = NULL) {
  fb <- flowBunch()
  fb@pheno <- data.frame(
    file_no = 1:3, file_name = c("a.fcs", "b.fcs", "c.fcs"),
    sample_id = c("sA", "sB", "sC"),
    condition = c("ctrl", "treated", "ctrl"),
    batch = c(2, 1, 2), stringsAsFactors = FALSE
  )
  fb@panel <- data.frame(
    fcs_colname = c("FSC-A", "B1-A", "B2-A", "B3-A"),
    antigen = c("FSC-A", "CD3", "CD4", "CD8"), guess_antigen = NA,
    transf_method = c(NA, "asinh", "asinh", "asinh"),
    transf_params = c(NA, 5, 5, 150),
    is_type = c(NA, "1", "1", NA), stringsAsFactors = FALSE
  )
  if (!is.null(extra_panel)) fb@panel <- cbind(fb@panel, extra_panel)
  fb <- fb_tr_update_from_panel(fb)
  set.seed(1)
  n <- c(4, 3, 5)
  raw <- data.frame(
    `FSC-A` = runif(sum(n), 1e4, 2e5), `B1-A` = rexp(sum(n), 0.01),
    `B2-A` = rexp(sum(n), 0.02), `B3-A` = rexp(sum(n), 0.005),
    file_no = rep(1:3, n), cell_no = unlist(lapply(n, seq_len)),
    check.names = FALSE
  )
  fb@exprs <- if (transformed) .fb_apply_funs(raw, fb@options$transforms) else raw
  fb@options$transformed <- transformed
  attr(fb, "raw") <- raw
  fb
}

raw_of <- function(fb) attr(fb, "raw")
