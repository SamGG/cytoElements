#' @title fb_as_sce
#'
#' @description Convert a flowBunch to a SingleCellExperiment object.
#'
#' @param fb a flowBunch.
#' @param assay_name string, name of the assay slot.
#'
#' @return A SingleCellExperiment object.
#' @importFrom S4Vectors DataFrame
#' @export
#'
#' @examples
#' # sce <- fb_as_sce(fb)

fb_as_sce <- function(
    fb,
    assay_name = "exprs"
) {
  # --- exprs ---------------------------------------------------------------
  xprs <- fb@exprs
  if (is.null(xprs) || (is.data.frame(xprs) && ncol(xprs) == 0L))
    stop("flowBunch has no exprs loaded; call fb_load_cells first.")
  # extract the cell- and channel-columns
  cell_no_col <- match("cell_no", colnames(xprs))
  file_no_col <- match("file_no", colnames(xprs))
  if (is.na(cell_no_col)) cell_no_col <- 0L
  if (is.na(file_no_col)) file_no_col <- 0L

  marker_cols <- setdiff(seq_along(colnames(xprs)), c(cell_no_col, file_no_col))
  marker_cols <- marker_cols[marker_cols > 0L]

  assay_mat <- as.matrix(xprs[, marker_cols, drop = FALSE])
  rownames(assay_mat) <- colnames(xprs)[marker_cols]
  assay_mat <- t(assay_mat)  # features x cells

  # --- colData (one row per cell) ------------------------------------------
  col_df <- data.frame(
    row.names = seq_len(ncol(assay_mat)),
    cell_no = xprs$cell_no
  )
  if (file_no_col > 0L) col_df$file_no <- xprs$file_no

  # attach pheno columns replicated per cell
  if (!is.null(fb@pheno)) {
    if (is.null(col_df$file_no))
      stop("fb_as_sce: @exprs has no file_no; cannot replicate pheno columns.")
    fno_key <- fb@pheno$file_no
    for (col in setdiff(colnames(fb@pheno), "file_no")) {
      col_df[[col]] <- fb@pheno[[col]][match(col_df$file_no, fno_key)]
    }
  }
  col_df <- DataFrame(col_df)

  # --- rowData (one row per marker) ----------------------------------------
  row_df <- DataFrame(fcs_colname = colnames(assay_mat))
  if (!is.null(fb@panel) && nrow(fb@panel) >= nrow(assay_mat)) {
    # match panel rows to assay rows by fcs_colname
    for (col in setdiff(colnames(fb@panel), "fcs_colname")) {
      if (col == "row") next
      row_df[[col]] <- fb@panel[[col]][
        match(colnames(assay_mat), fb@panel$fcs_colname)]
    }
  }

  # --- reducedDim ------------------------------------------------------------
  # flowBunch does not have reducedDimNames/reducedDim methods (it is not a
  # SummarizedExperiment subclass), so we access the slot directly.  Once
  # methods are defined on flowBunch, this block should switch to the
  # reducedDimNames() / reducedDim() accessor API (matching sce_as_fb).
  rd <- list()
  if (!is.null(fb@reducedDim) && length(names(fb@reducedDim)) > 0L) {
    for (nm in names(fb@reducedDim)) {
      rd[[nm]] <- fb@reducedDim[[nm]]
    }
  }

  # --- SingleCellExperiment ------------------------------------------------
  SingleCellExperiment::SingleCellExperiment(
    assays = setNames(list(assay_mat), assay_name),
    colData = col_df,
    rowData = row_df,
    reducedDims = if (length(rd) > 0L) rd else NULL
  )
}


#' @title sce_as_fb
#'
#' @description Convert a SingleCellExperiment back to a flowBunch.
#'
#' @param sce a SingleCellExperiment.
#' @param fb a flowBunch (if NULL, creates a new one).
#' @param assay_name string, name of the assay slot to extract.
#' @param sample_id_col string, name of the sample_id column in colData.
#' @param cell_no_col string, name of the cell_no column in colData.
#'
#' @return A flowBunch.
#' @importFrom S4Vectors DataFrame
#' @importFrom SingleCellExperiment reducedDimNames reducedDim
#' @export
#'
#' @examples
#' # fb <- sce_as_fb(sce, fb)

sce_as_fb <- function(
    sce,
    fb = NULL,
    assay_name = "exprs",
    sample_id_col = "sample_id",
    cell_no_col = "cell_no"
) {
  # --- exprs (cells x markers) ---------------------------------------------
  assay_mat <- t(assay(sce, assay_name))  # cells x markers
  assay_mat <- as.data.frame(assay_mat, stringsAsFactors = FALSE)

  # add per-cell metadata columns to assay_mat
  if (!cell_no_col %in% colnames(sce@colData)) {
    cell_no_col <- "row.names"
  }
  assay_mat$cell_no <- as.integer(sce@colData[[cell_no_col]])

  if (!sample_id_col %in% colnames(sce@colData)) {
    stop("Cannot find sample_id column in colData; cannot create file_no.")
  }
  assay_mat[[sample_id_col]] <- as.character(sce@colData[[sample_id_col]])

  # build pheno
  pheno_df <- unique(sce@colData[, c(sample_id_col, cell_no_col), drop = FALSE])
  pheno_df <- as.data.frame(pheno_df, stringsAsFactors = FALSE)
  pheno_df$file_no <- seq_len(nrow(pheno_df))

  # merge file_no back into assay
  assay_mat$file_no <- as.integer(
    pheno_df$file_no[match(
      as.character(assay_mat[[sample_id_col]]), pheno_df[[sample_id_col]])]
  )

  # file_name (create placeholder if not present)
  if (!is.null(fb) && !is.null(fb@pheno) && "file_name" %in% colnames(fb@pheno)) {
    pheno_df$file_name <- pheno_df$file_name[
      match(pheno_df$file_no, fb@pheno$file_no)]
  } else {
    pheno_df$file_name <- paste0(pheno_df[[sample_id_col]], ".fcs")
  }

  # --- panel ---------------------------------------------------------------
  markers <- rownames(sce@rowData)
  panel_df <- DataFrame(fcs_colname = markers, antigen = markers)
  extra_cols <- setdiff(colnames(sce@rowData), c("fcs_colname", "row"))
  if (length(extra_cols) > 0L) {
    for (col in extra_cols) {
      panel_df[[col]] <- sce@rowData[[col]]
    }
  }

  # --- reducedDim ----------------------------------------------------------
  # sce_as_fb uses reducedDimNames() / reducedDim() from SummarizedExperiment;
  # fb_as_sce uses the slot directly because flowBunch lacks those methods.
  # See the TODO comment in the fb_as_sce reducedDim block above.
  rd <- list()
  rd_names <- reducedDimNames(sce)
  if (length(rd_names) > 0L) {
    for (nm in rd_names) {
      rd[[nm]] <- reducedDim(sce, nm)
    }
  }

  # --- flowBunch -----------------------------------------------------------
  if (is.null(fb)) {
    fb <- new("flowBunch")
  }

  fb@exprs <- assay_mat
  fb@pheno <- DataFrame(pheno_df)
  fb@panel <- panel_df
  fb@reducedDim <- if (length(rd) > 0L) rd else NULL

  fb
}
